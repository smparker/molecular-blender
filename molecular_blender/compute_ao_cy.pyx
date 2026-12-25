#distutils: language = c++
#cython: cdivision = True
# -*- coding: utf-8 -*-
#
#  Molecular Blender
#  Filename: compute_ao_cy.py
#  Copyright (C) 2017-2025 Shane Parker
#
#  This file is part of Molecular Blender.
#
#  Molecular Blender is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3, or (at your option)
#  any later version.
#
#  Molecular Blender is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU Library General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with Molecular Blender; see COPYING.
#  If not, see <http://www.gnu.org/licenses/>.
#

"""Classes and functions to compute orbital values in real space."""

cimport cython

import math
import numpy as np
cimport numpy as np

from numpy cimport ndarray
from libc.math cimport sqrt, exp, fabs, ceil
from libcpp.vector cimport vector

DTYPE = np.float32
ctypedef np.float32_t DTYPE_t

DEF CYDEBUG = False
# The AO values and their density-matrix product coexist during contraction.
# Larger pieces are slower, because they do not fit in the processor cache.
_DENSITY_WORKSPACE_BYTES = 4 * 1024**2

from .constants import ang2bohr
from .compute_ao_py import density_shell_weights, shell_screening_parameters
from .containing_isovalues import isovalue_containing_proportion

molden_shorder = [[""],
           ["x", "y", "z"],
           ["xx", "yy", "zz", "xy", "xz", "yz"],
           ["xxx", "yyy", "zzz", "xyy", "xxy",
            "xxz", "xzz", "yzz", "yyz", "xyz"],
           ["xxxx", "yyyy", "zzzz", "xxxy", "xxxz", "yyyx", "yyyz", "zzzx", "zzzy",
            "xxyy", "xxzz", "yyzz", "xxyz", "yyxz", "zzxy"]
          ]

cdef gamma2n(i):
    """Returns Gamma(n/2), only for half-integers"""
    return np.array([gamma2n_impl(int(round(x))) for x in i])

cdef gamma2n_impl(i):
    """Returns gamma2n_impl(n) where n is input as 2*n=i"""
    if i <= 0:
        raise Exception("gamma2n_impl function cannot accept negative numbers")
    elif i == 2:
        return 1
    elif i == 1:
        return sqrt(np.pi)
    else:
        return (0.5 * i - 1.) * gamma2n_impl(i - 2)

ctypedef struct Interval:
    float low, high

cdef inline Interval axis_bounds(const DTYPE_t* axis, Py_ssize_t count) noexcept nogil:
    cdef Interval bounds
    cdef Py_ssize_t i
    bounds.low = bounds.high = axis[0]
    for i in range(1, count):
        bounds.low = min(bounds.low, axis[i])
        bounds.high = max(bounds.high, axis[i])
    return bounds

cdef inline float distance_to_interval(float x, Interval bounds) noexcept nogil:
    return max(0., bounds.low - x, x - bounds.high)

cdef class Shell:
    """ Fast Cython container for shell data"""
    cdef readonly float X, Y, Z
    cdef readonly int l, start, size
    cdef readonly const DTYPE_t[::1] center
    cdef readonly object exponents
    cdef public object prim_coeffs
    cdef public object norms
    cdef readonly object denormed_coeffs
    cdef public float mxx
    cdef readonly float most_diffuse
    cdef double log_envelope
    cdef readonly float screen_log_weight
    cdef readonly float logthr
    cdef public float mxnorm

    cdef const DTYPE_t[::1] exponent_view, radial_view

    def __init__(self, center, int l,
            exponents, coeff,
            int start, float thr=1e-6, float mxx=1.0,
            bint denorm=True):
        if self.exponents is not None:
            raise ValueError("A native shell is already initialized")
        if not 0 <= l <= 4 or start < 0:
            raise ValueError("Expected an s through g shell and nonnegative AO offset")
        center = np.array(center, dtype=DTYPE)
        if center.shape != (3,) or not np.isfinite(center).all():
            raise ValueError("Expected three finite shell coordinates")
        center.flags.writeable = False
        self.center = center

        self.X = center[0]
        self.Y = center[1]
        self.Z = center[2]

        self.l = int(l)

        self.start = start
        self.size = (self.l + 1) * (self.l + 2) // 2

        self.exponents = np.array(exponents, dtype=DTYPE)
        self.prim_coeffs = np.array(coeff, dtype=DTYPE)

        if (self.exponents.ndim != 1 or not self.exponents.size or
                self.prim_coeffs.shape != self.exponents.shape or
                not np.isfinite(self.exponents).all() or np.any(self.exponents <= 0) or
                not np.isfinite(self.prim_coeffs).all() or not np.isfinite(thr) or thr <= 0):
            raise ValueError("Expected positive finite exponents and threshold, and one finite coefficient per primitive")

        self.norms = 1.0 / np.sqrt(self.__norms(), dtype=DTYPE)
        if not denorm:
            self.norms[:,:] = 1.0
        sh_norms = 1.0 / np.sqrt(self.__shellnorms(), dtype=DTYPE) if denorm else 1.0
        self.denormed_coeffs = np.array(coeff, dtype=DTYPE) * sh_norms

        # most diffuse exponent in shell
        cdef int imin = np.argmin(self.exponents)
        self.mxx = mxx  # save max x just for use later
        self.most_diffuse = np.min(self.exponents)
        self.mxnorm = np.max(self.norms[:, imin]) * abs(self.prim_coeffs[imin])
        self.log_envelope, self.screen_log_weight = shell_screening_parameters(l, self.most_diffuse, self.denormed_coeffs)
        self.logthr = self.screen_log_weight * (self.log_envelope - math.log(thr))

        # Pin primitive storage for point, plane and grid queries.
        self.exponents.flags.writeable = False
        self.denormed_coeffs.flags.writeable = False
        self.exponent_view = self.exponents
        self.radial_view = self.denormed_coeffs

    def __norms(self):
        """Returns [nL, nexp] array of norms"""
        out = np.zeros([self.size, len(self.exponents)], dtype=DTYPE)
        for ixyz, xyz in enumerate(molden_shorder[self.l]):
            cxyz = [xyz.count("x"), xyz.count("y"), xyz.count("z")]
            for ig, ex in enumerate(self.exponents):
                out[ixyz, ig] = gaussian_overlap(
                    self.center, ex, cxyz, self.center, ex, cxyz)

        return out

    def __shellnorms(self):
        """
        Returns [nexp] array of shell norms, i.e., norms of Gaussians with all angular
        in the x-direction. For example, for L=2, norms of exp(-zeta r^2) x x.
        """
        out = np.zeros_like(self.exponents, dtype=DTYPE)
        for ig, ex in enumerate(self.exponents):
            out[ig] = gaussian_overlap(self.center, ex, [ self.l, 0, 0 ], self.center, ex, [ self.l, 0, 0 ])
        return out

    def bounding_box_size(self, thr, logmxcoeff=0.0):
        """Returns half the edgelength of a box outside of which the shell
        is guaranteed to be below the given threshold"""
        rr = self.screen_log_weight * (self.log_envelope + logmxcoeff - math.log(thr))
        return math.sqrt(max(0.0, rr))

    @cython.boundscheck(CYDEBUG)
    @cython.wraparound(CYDEBUG)
    @cython.initializedcheck(CYDEBUG)
    @cython.nonecheck(CYDEBUG)
    cpdef float value(self, DTYPE_t x, DTYPE_t y, DTYPE_t z, ndarray[DTYPE_t, ndim=1] coeff,
            float logmxcoeff=0.):

        cdef float dx = x - self.X
        cdef float dy = y - self.Y
        cdef float dz = z - self.Z

        cdef float sqrt3 = sqrt(3.0)
        cdef float sqrt5 = sqrt(5.0)
        cdef float sqrt15 = sqrt(15.0)
        cdef float sqrt_35_5 = sqrt(35.0/5.0)
        cdef float sqrt_35_3 = sqrt(35.0/3.0)
        cdef float sqrt_35_1 = sqrt(35.0/1.0)

        cdef float logthresh = self.logthr + self.screen_log_weight * logmxcoeff

        cdef Py_ssize_t nexp = self.exponent_view.shape[0]
        cdef int l = self.l
        cdef int shellsize = self.size

        cdef const DTYPE_t[::1] exponents = self.exponent_view
        cdef const DTYPE_t[::1] denormed_coeffs = self.radial_view

        if coeff is None or coeff.shape[0] < shellsize:
            raise ValueError("Too few coefficients for this shell")
        cdef float rr = dx*dx + dy*dy + dz*dz
        if rr >= logthresh:
            return 0.0

        cdef float radial = 0.0

        for iexp in range(nexp):
            radial += denormed_coeffs[iexp] * exp(-exponents[iexp]*rr)

        cdef float out = 0.0

        if l == 0:
            out += radial * coeff[0]
        elif l == 1:
            out += radial * (
                      coeff[0] * dx
                    + coeff[1] * dy
                    + coeff[2] * dz)
        elif l == 2:
            out += radial * (
                      coeff[0] * dx*dx
                    + coeff[1] * dy*dy
                    + coeff[2] * dz*dz
                    + coeff[3] * dx*dy * sqrt3
                    + coeff[4] * dx*dz * sqrt3
                    + coeff[5] * dy*dz * sqrt3
                    )
        elif l == 3:
            out += radial * (
                      coeff[0] * dx*dx*dx
                    + coeff[1] * dy*dy*dy
                    + coeff[2] * dz*dz*dz
                    + coeff[3] * dx*dy*dy * sqrt5
                    + coeff[4] * dx*dx*dy * sqrt5
                    + coeff[5] * dx*dx*dz * sqrt5
                    + coeff[6] * dx*dz*dz * sqrt5
                    + coeff[7] * dy*dz*dz * sqrt5
                    + coeff[8] * dy*dy*dz * sqrt5
                    + coeff[9] * dx*dy*dz * sqrt15
                    )
        elif l == 4:
            out += radial * (
                      coeff[0] * dx*dx*dx*dx
                    + coeff[1] * dy*dy*dy*dy
                    + coeff[2] * dz*dz*dz*dz
                    + coeff[3] * dx*dx*dx*dy * sqrt_35_5
                    + coeff[4] * dx*dx*dx*dz * sqrt_35_5
                    + coeff[5] * dy*dy*dy*dx * sqrt_35_5
                    + coeff[6] * dy*dy*dy*dz * sqrt_35_5
                    + coeff[7] * dz*dz*dz*dx * sqrt_35_5
                    + coeff[8] * dz*dz*dz*dy * sqrt_35_5
                    + coeff[9] * dx*dx*dy*dy * sqrt_35_3
                    + coeff[10] * dx*dx*dz*dz * sqrt_35_3
                    + coeff[11] * dy*dy*dz*dz * sqrt_35_3
                    + coeff[12] * dx*dx*dy*dz * sqrt_35_1
                    + coeff[13] * dy*dy*dx*dz * sqrt_35_1
                    + coeff[14] * dz*dz*dx*dy * sqrt_35_1
                    )
        return out

    @cython.boundscheck(CYDEBUG)
    @cython.wraparound(CYDEBUG)
    @cython.initializedcheck(CYDEBUG)
    @cython.nonecheck(CYDEBUG)
    cpdef void add_plane_values(self, const DTYPE_t[::1] xx,
            const DTYPE_t[::1] yy, float z_a,
            const DTYPE_t[::1] coeff,
            DTYPE_t[:,::1] target, float logmxcoeff=0.0):

        cdef float X = self.X
        cdef float Y = self.Y
        cdef float Z = self.Z

        cdef float logthresh = self.logthr + self.screen_log_weight * logmxcoeff

        cdef Py_ssize_t nx = len(xx)
        cdef Py_ssize_t ny = len(yy)

        cdef Py_ssize_t nexp = self.exponent_view.shape[0]

        cdef int l = self.l
        cdef int shellsize = self.size

        if coeff.shape[0] < shellsize or target.shape[0] != nx or target.shape[1] != ny:
            raise ValueError("Plane buffer dimensions do not match the shell and grid")
        if nx == 0 or ny == 0:
            return
        cdef float min_x = distance_to_interval(X, axis_bounds(&xx[0], nx))
        cdef float min_y = distance_to_interval(Y, axis_bounds(&yy[0], ny))
        cdef float min_z = fabs(z_a - Z)

        cdef float min_rr = min_x*min_x + min_y*min_y + min_z*min_z
        if min_rr >= logthresh:
            return

        cdef float sqrt3 = sqrt(3.0)
        cdef float sqrt5 = sqrt(5.0)
        cdef float sqrt15 = sqrt(15.0)
        cdef float sqrt_35_5 = sqrt(35.0/5.0)
        cdef float sqrt_35_3 = sqrt(35.0/3.0)
        cdef float sqrt_35_1 = sqrt(35.0/1.0)

        cdef float dx, dy, dz, radial

        cdef const DTYPE_t[::1] denormed_coeffs = self.radial_view
        cdef const DTYPE_t[::1] exponents = self.exponent_view

        cdef ndarray[DTYPE_t, ndim=2] expyy = np.zeros([ny, nexp], dtype=DTYPE)
        cdef ndarray[DTYPE_t, ndim=1] expxx = np.zeros(nexp, dtype=DTYPE)

        for iy in range(ny):
            dy = yy[iy] - Y
            for iexp in range(nexp):
                expyy[iy, iexp] = exp(-exponents[iexp]*dy*dy)

        dz = z_a - Z
        for ix in range(nx):
            dx = xx[ix] - X
            for iexp in range(nexp):
                expxx[iexp] = exp(-exponents[iexp] * (dx*dx + dz*dz)) * denormed_coeffs[iexp]

            for iy in range(ny):
                dy = yy[iy] - Y

                if (dx*dx + dy*dy + dz*dz >= logthresh):
                    continue

                radial = 0.0
                for iexp in range(nexp):
                    radial += expxx[iexp] * expyy[iy, iexp]

                if l == 0:
                    target[ix,iy] += radial * coeff[0]
                elif l == 1:
                    target[ix,iy] += radial * (
                              coeff[0] * dx
                            + coeff[1] * dy
                            + coeff[2] * dz)
                elif l == 2:
                    target[ix,iy] += radial * (
                              coeff[0] * dx*dx
                            + coeff[1] * dy*dy
                            + coeff[2] * dz*dz
                            + coeff[3] * dx*dy * sqrt3
                            + coeff[4] * dx*dz * sqrt3
                            + coeff[5] * dy*dz * sqrt3
                            )
                elif l == 3:
                    target[ix,iy] += radial * (
                              coeff[0] * dx*dx*dx
                            + coeff[1] * dy*dy*dy
                            + coeff[2] * dz*dz*dz
                            + coeff[3] * dx*dy*dy * sqrt5
                            + coeff[4] * dx*dx*dy * sqrt5
                            + coeff[5] * dx*dx*dz * sqrt5
                            + coeff[6] * dx*dz*dz * sqrt5
                            + coeff[7] * dy*dz*dz * sqrt5
                            + coeff[8] * dy*dy*dz * sqrt5
                            + coeff[9] * dx*dy*dz * sqrt15
                            )
                elif l == 4:
                    target[ix,iy] += radial * (
                              coeff[0] * dx*dx*dx*dx
                            + coeff[1] * dy*dy*dy*dy
                            + coeff[2] * dz*dz*dz*dz
                            + coeff[3] * dx*dx*dx*dy * sqrt_35_5
                            + coeff[4] * dx*dx*dx*dz * sqrt_35_5
                            + coeff[5] * dy*dy*dy*dx * sqrt_35_5
                            + coeff[6] * dy*dy*dy*dz * sqrt_35_5
                            + coeff[7] * dz*dz*dz*dx * sqrt_35_5
                            + coeff[8] * dz*dz*dz*dy * sqrt_35_5
                            + coeff[9] * dx*dx*dy*dy * sqrt_35_3
                            + coeff[10] * dx*dx*dz*dz * sqrt_35_3
                            + coeff[11] * dy*dy*dz*dz * sqrt_35_3
                            + coeff[12] * dx*dx*dy*dz * sqrt_35_1
                            + coeff[13] * dy*dy*dx*dz * sqrt_35_1
                            + coeff[14] * dz*dz*dx*dy * sqrt_35_1
                            )

    @cython.boundscheck(CYDEBUG)
    @cython.wraparound(CYDEBUG)
    @cython.initializedcheck(CYDEBUG)
    @cython.nonecheck(CYDEBUG)
    cpdef bint compute_chi_plane(self, const DTYPE_t[::1] xx,
            const DTYPE_t[::1] yy, float z_a,
            DTYPE_t[:,:,::1] target, float logmxcoeff=0.0):

        cdef float x = self.X
        cdef float y = self.Y
        cdef float z = self.Z

        cdef float logthresh = self.logthr + self.screen_log_weight * logmxcoeff

        cdef Py_ssize_t nx = len(xx)
        cdef Py_ssize_t ny = len(yy)

        cdef Py_ssize_t nexp = self.exponent_view.shape[0]

        cdef int l = self.l
        cdef int shellsize = self.size

        if target.shape[0] < shellsize or target.shape[1] != nx or target.shape[2] != ny:
            raise ValueError("Plane buffer dimensions do not match the shell and grid")
        if nx == 0 or ny == 0:
            return False
        cdef float min_x = distance_to_interval(x, axis_bounds(&xx[0], nx))
        cdef float min_y = distance_to_interval(y, axis_bounds(&yy[0], ny))
        cdef float min_z = fabs(z_a - z)

        cdef float min_rr = min_x*min_x + min_y*min_y + min_z*min_z
        if min_rr >= logthresh:
            return False

        cdef float sqrt3 = sqrt(3.0)
        cdef float sqrt5 = sqrt(5.0)
        cdef float sqrt15 = sqrt(15.0)
        cdef float sqrt_35_5 = sqrt(35.0/5.0)
        cdef float sqrt_35_3 = sqrt(35.0/3.0)
        cdef float sqrt_35_1 = sqrt(35.0/1.0)

        cdef float dx, dy, dz, radial

        cdef const DTYPE_t[::1] denormed_coeffs = self.radial_view
        cdef const DTYPE_t[::1] exponents = self.exponent_view

        cdef ndarray[DTYPE_t, ndim=2] expyy = np.zeros([ny, nexp], dtype=DTYPE)
        cdef ndarray[DTYPE_t, ndim=1] expxx = np.zeros(nexp, dtype=DTYPE)

        for iy in range(ny):
            dy = yy[iy] - y
            for iexp in range(nexp):
                expyy[iy, iexp] = exp(-exponents[iexp]*dy*dy)

        dz = z_a - z

        cdef int icoeff = 0
        for ix in range(nx):
            dx = xx[ix] - x
            for iexp in range(nexp):
                expxx[iexp] = exp(-exponents[iexp] * (dx*dx + dz*dz)) * denormed_coeffs[iexp]

            for iy in range(ny):
                dy = yy[iy] - y

                if (dx*dx + dy*dy + dz*dz >= logthresh):
                    continue

                radial = 0.0
                for iexp in range(nexp):
                    radial += expxx[iexp] * expyy[iy, iexp]

                if l == 0:
                    target[icoeff,ix,iy] = radial
                elif l == 1:
                    target[icoeff,ix,iy] = radial * dx
                    target[icoeff+1,ix,iy] = radial * dy
                    target[icoeff+2,ix,iy] = radial * dz
                elif l == 2:
                    target[icoeff,ix,iy] = radial * dx*dx
                    target[icoeff+1,ix,iy] = radial * dy*dy
                    target[icoeff+2,ix,iy] = radial * dz*dz
                    target[icoeff+3,ix,iy] = radial * dx*dy * sqrt3
                    target[icoeff+4,ix,iy] = radial * dx*dz * sqrt3
                    target[icoeff+5,ix,iy] = radial * dy*dz * sqrt3
                elif l == 3:
                    target[icoeff,ix,iy] = radial * dx*dx*dx
                    target[icoeff+1,ix,iy] = radial * dy*dy*dy
                    target[icoeff+2,ix,iy] = radial * dz*dz*dz
                    target[icoeff+3,ix,iy] = radial * dx*dy*dy * sqrt5
                    target[icoeff+4,ix,iy] = radial * dx*dx*dy * sqrt5
                    target[icoeff+5,ix,iy] = radial * dx*dx*dz * sqrt5
                    target[icoeff+6,ix,iy] = radial * dx*dz*dz * sqrt5
                    target[icoeff+7,ix,iy] = radial * dy*dz*dz * sqrt5
                    target[icoeff+8,ix,iy] = radial * dy*dy*dz * sqrt5
                    target[icoeff+9,ix,iy] = radial * dx*dy*dz * sqrt15
                elif l == 4:
                    target[icoeff,ix,iy] = radial * dx*dx*dx*dx
                    target[icoeff+1,ix,iy] = radial * dy*dy*dy*dy
                    target[icoeff+2,ix,iy] = radial * dz*dz*dz*dz
                    target[icoeff+3,ix,iy] = radial * dx*dx*dx*dy * sqrt_35_5
                    target[icoeff+4,ix,iy] = radial * dx*dx*dx*dz * sqrt_35_5
                    target[icoeff+5,ix,iy] = radial * dy*dy*dy*dx * sqrt_35_5
                    target[icoeff+6,ix,iy] = radial * dy*dy*dy*dz * sqrt_35_5
                    target[icoeff+7,ix,iy] = radial * dz*dz*dz*dx * sqrt_35_5
                    target[icoeff+8,ix,iy] = radial * dz*dz*dz*dy * sqrt_35_5
                    target[icoeff+9,ix,iy] = radial * dx*dx*dy*dy * sqrt_35_3
                    target[icoeff+10,ix,iy] = radial * dx*dx*dz*dz * sqrt_35_3
                    target[icoeff+11,ix,iy] = radial * dy*dy*dz*dz * sqrt_35_3
                    target[icoeff+12,ix,iy] = radial * dx*dx*dy*dz * sqrt_35_1
                    target[icoeff+13,ix,iy] = radial * dy*dy*dx*dz * sqrt_35_1
                    target[icoeff+14,ix,iy] = radial * dz*dz*dx*dy * sqrt_35_1
        return True


def gaussian_overlap(axyz, aexp, apoly, bxyz, bexp, bpoly):
    """returns overlap integral for gaussians centered at xyz with exponents exp
    and angular momentum poly"""
    abpoly = [k + n for k, n in zip(apoly, bpoly)]
    if any([i % 2 == 1 for i in abpoly]):
        return 0.0
    abpoly = np.array(abpoly, dtype=DTYPE) + 1.
    fac = np.power(aexp + bexp, -0.5 * abpoly, dtype=DTYPE)
    gam = gamma2n(abpoly)
    return np.prod(fac * gam)


@cython.boundscheck(CYDEBUG)
@cython.wraparound(CYDEBUG)
@cython.initializedcheck(CYDEBUG)
@cython.nonecheck(CYDEBUG)
cdef void z_polynomial(int l, const DTYPE_t* k, float x, float y, float* c) noexcept nogil:
    """Collect one shell's angular part at fixed x and y into powers of z: sum of c[n] z^n.

    k holds the AO coefficients in molden_shorder.
    """
    cdef float sqrt3 = 1.7320508075688772
    cdef float sqrt5 = 2.23606797749979
    cdef float sqrt15 = 3.872983346207417
    cdef float sqrt_35_5 = 2.6457513110645907
    cdef float sqrt_35_3 = 3.415650255319866
    cdef float sqrt_35_1 = 5.916079783099616
    if l == 0:
        c[0] = k[0]
    elif l == 1:
        c[0] = k[0]*x + k[1]*y
        c[1] = k[2]
    elif l == 2:
        c[0] = k[0]*x*x + k[1]*y*y + k[3]*x*y*sqrt3
        c[1] = (k[4]*x + k[5]*y)*sqrt3
        c[2] = k[2]
    elif l == 3:
        c[0] = k[0]*x*x*x + k[1]*y*y*y + (k[3]*x*y*y + k[4]*x*x*y)*sqrt5
        c[1] = (k[5]*x*x + k[8]*y*y)*sqrt5 + k[9]*x*y*sqrt15
        c[2] = (k[6]*x + k[7]*y)*sqrt5
        c[3] = k[2]
    else:
        c[0] = k[0]*x*x*x*x + k[1]*y*y*y*y + (k[3]*x*x*x*y + k[5]*y*y*y*x)*sqrt_35_5 + k[9]*x*x*y*y*sqrt_35_3
        c[1] = (k[4]*x*x*x + k[6]*y*y*y)*sqrt_35_5 + (k[12]*x*x*y + k[13]*y*y*x)*sqrt_35_1
        c[2] = (k[10]*x*x + k[11]*y*y)*sqrt_35_3 + k[14]*x*y*sqrt_35_1
        c[3] = (k[7]*x + k[8]*y)*sqrt_35_5
        c[4] = k[2]


@cython.boundscheck(CYDEBUG)
@cython.wraparound(CYDEBUG)
@cython.initializedcheck(CYDEBUG)
@cython.nonecheck(CYDEBUG)
cdef void add_row(int l, const float* c, const DTYPE_t* radial, const DTYPE_t* dz,
        Py_ssize_t first, Py_ssize_t last, DTYPE_t* target) noexcept nogil:
    """Add radial(z) times the angular polynomial. Each loop is simple enough to vectorize."""
    cdef Py_ssize_t iz
    cdef float c0 = c[0], c1 = c[1], c2 = c[2], c3 = c[3], c4 = c[4]
    if l == 0:
        for iz in range(first, last):
            target[iz] += radial[iz]*c0
    elif l == 1:
        for iz in range(first, last):
            target[iz] += radial[iz]*(c0 + dz[iz]*c1)
    elif l == 2:
        for iz in range(first, last):
            target[iz] += radial[iz]*(c0 + dz[iz]*(c1 + dz[iz]*c2))
    elif l == 3:
        for iz in range(first, last):
            target[iz] += radial[iz]*(c0 + dz[iz]*(c1 + dz[iz]*(c2 + dz[iz]*c3)))
    else:
        for iz in range(first, last):
            target[iz] += radial[iz]*(c0 + dz[iz]*(c1 + dz[iz]*(c2 + dz[iz]*(c3 + dz[iz]*c4))))


@cython.boundscheck(CYDEBUG)
@cython.wraparound(CYDEBUG)
@cython.initializedcheck(CYDEBUG)
@cython.nonecheck(CYDEBUG)
cdef void fill_factors(DTYPE_t* table, const DTYPE_t* axis, Py_ssize_t n, float center,
        const DTYPE_t* exponents, Py_ssize_t nprimitives) noexcept nogil:
    """Tabulate exp(-a d^2) along one axis, one row per primitive."""
    cdef Py_ssize_t i, iexp
    cdef float d
    for iexp in range(nprimitives):
        for i in range(n):
            d = axis[i] - center
            table[iexp*n + i] = exp(-exponents[iexp]*d*d)


# The axes multiplied in each Cartesian component and its normalization, from s
# through g in molden_shorder. Shell l starts at component l(l+1)(l+2)/6.
cdef int component_axes[35][4]
cdef float component_norms[35]

def _fill_components():
    odd = [1, 1, 3, 15, 105]  # (2n-1)!!
    for i, name in enumerate(name for shell in molden_shorder for name in shell):
        for j, axis in enumerate(name):
            component_axes[i][j] = "xyz".index(axis)
        component_norms[i] = math.sqrt(odd[len(name)] / math.prod(odd[name.count(axis)] for axis in "xyz"))

_fill_components()


@cython.boundscheck(CYDEBUG)
@cython.wraparound(CYDEBUG)
@cython.initializedcheck(CYDEBUG)
@cython.nonecheck(CYDEBUG)
cdef void fill_components(int l, const DTYPE_t* radial, const DTYPE_t* offsets, Py_ssize_t npoints,
        DTYPE_t* target) noexcept nogil:
    """Write one row of npoints for every component of a shell.

    offsets holds the x, y and z distances from the center in three such rows.
    """
    cdef Py_ssize_t i
    cdef int component, start = l*(l+1)*(l+2)//6
    cdef const DTYPE_t* a
    cdef const DTYPE_t* b
    cdef const DTYPE_t* c
    cdef const DTYPE_t* d
    cdef float norm
    for component in range(start, start + (l+1)*(l+2)//2):
        norm = component_norms[component]
        a = offsets + component_axes[component][0]*npoints
        b = offsets + component_axes[component][1]*npoints
        c = offsets + component_axes[component][2]*npoints
        d = offsets + component_axes[component][3]*npoints
        if l == 0:
            for i in range(npoints):
                target[i] = radial[i]
        elif l == 1:
            for i in range(npoints):
                target[i] = radial[i]*a[i]
        elif l == 2:
            for i in range(npoints):
                target[i] = norm*radial[i]*a[i]*b[i]
        elif l == 3:
            for i in range(npoints):
                target[i] = norm*radial[i]*a[i]*b[i]*c[i]
        else:
            for i in range(npoints):
                target[i] = norm*radial[i]*a[i]*b[i]*c[i]*d[i]
        target += npoints


cdef tuple checked_shells(shells, Py_ssize_t nao):
    owners = tuple(shells)
    if not owners:
        raise ValueError("Expected at least one basis shell")
    for item in owners:
        if not isinstance(item, Shell):
            raise TypeError("Expected a native basis shell")
        if (<Shell>item).radial_view is None or (<Shell>item).start > nao - (<Shell>item).size:
            raise ValueError("Shell AO range exceeds the coefficient array")
    return owners

cdef class OrbitalCalculater:
    """Computes value of orbital at real space points"""
    cdef tuple shells
    cdef object coeff
    cdef DTYPE_t[:] logmxcoeff
    cdef DTYPE_t[::1] _coeff_c

    def __init__(self, shells, coeff):
        self.coeff = np.array(coeff, dtype=DTYPE, order="C", copy=True)
        if self.coeff.ndim != 1 or not np.isfinite(self.coeff).all():
            raise ValueError("Expected a finite vector of orbital coefficients")
        self._coeff_c = self.coeff
        self.shells = checked_shells(shells, len(self.coeff))

        # use very small number to replace zeros
        self.logmxcoeff = np.log(np.array([
            max(np.max(abs(self.coeff[sh.start:sh.start + sh.size])), 1e-30)
            for sh in self.shells], dtype=DTYPE))

    def bounding_box(self, thr=1.0e-5):
        """returns lower and upper limits of box (in bohr) that should fully contain orbital"""
        # find lower bounds
        p0 = [np.min([sh.center[ixyz] - sh.bounding_box_size(thr, lmx)
                      for sh, lmx in zip(self.shells, self.logmxcoeff)]) for ixyz in range(3)]

        # find upper bounds
        p1 = [np.max([sh.center[ixyz] + sh.bounding_box_size(thr, lmx)
                      for sh, lmx in zip(self.shells, self.logmxcoeff)]) for ixyz in range(3)]

        return p0, p1

    cpdef value(self, x, y, z):
        """Returns value of the orbital at specified point"""
        out = 0.0
        for sh, lmx in zip(self.shells, self.logmxcoeff):
            val = sh.value(x, y, z, self.coeff[sh.start:sh.start+sh.size], logmxcoeff=lmx)
            out += val
        return out

    cpdef plane_values(self, xvals, yvals, z_a):
        out = np.zeros([len(xvals), len(yvals)], dtype=DTYPE)
        xvals, yvals = np.ascontiguousarray(xvals, dtype=DTYPE), np.ascontiguousarray(yvals, dtype=DTYPE)
        for sh, lmx in zip(self.shells, self.logmxcoeff):
            sh.add_plane_values(xvals, yvals, z_a, self.coeff[sh.start:sh.start+sh.size],
                    out, logmxcoeff=lmx)
        return out

    @cython.boundscheck(CYDEBUG)
    @cython.wraparound(CYDEBUG)
    @cython.initializedcheck(CYDEBUG)
    @cython.nonecheck(CYDEBUG)
    cpdef box_values(self, ndarray[DTYPE_t, ndim=1] xvals,
            ndarray[DTYPE_t, ndim=1] yvals,
            ndarray[DTYPE_t, ndim=1] zvals):
        if xvals is None or yvals is None or zvals is None:
            raise ValueError("Expected three grid axes")
        return self.lattice(xvals, yvals, zvals).block((0, 0, 0), (len(xvals), len(yvals), len(zvals)))

    def lattice(self, xvals, yvals, zvals):
        """Prepare this orbital for evaluation in blocks of one rectilinear grid."""
        return OrbitalLattice(self, xvals, yvals, zvals)

    def isovalue_containing_proportion(self, values=[0.90], resolution=0.2*ang2bohr, box=None):
        if box is None:
            p0, p1 = self.bounding_box(1e-4)
        else:
            p0, p1 = box

        npoints = [ int(math.ceil((b - a)/resolution)) for a, b in zip(p0, p1) ]

        xvals, yvals, zvals = [ np.linspace(a, b, num=n, endpoint=True, dtype=DTYPE) for a, b, n in zip(p0, p1, npoints) ]
        dV = (xvals[1] - xvals[0]) * (yvals[1] - yvals[0]) * (zvals[1] - zvals[0])
        boxvalues = self.box_values(xvals, yvals, zvals).reshape(-1)

        return isovalue_containing_proportion(values, boxvalues, dV)

ctypedef struct LatticeShell:
    float X, Y, Z
    float cutoff        # squared radius beyond which the shell is negligible
    int l
    Py_ssize_t start    # first AO coefficient
    Py_ssize_t row      # first primitive in the factor tables
    Py_ssize_t nprimitives

ctypedef struct GridBlock:
    Py_ssize_t x0, y0, z0
    Py_ssize_t nx, ny, nz
    Interval xbounds, ybounds, zbounds

cdef inline float squared_distance(const LatticeShell* sh, const GridBlock* block) noexcept nogil:
    cdef float dx = distance_to_interval(sh.X, block.xbounds)
    cdef float dy = distance_to_interval(sh.Y, block.ybounds)
    cdef float dz = distance_to_interval(sh.Z, block.zbounds)
    return dx*dx + dy*dy + dz*dz


cdef class ShellLattice:
    """Basis shells on a fixed rectilinear grid.

    Every Gaussian is a product of x, y and z factors. They are tabulated once for
    the whole grid, so a block only forms products. Nothing changes after
    construction, and block() releases the GIL: threads can share a lattice.
    """
    cdef DTYPE_t[::1] x, y, z
    cdef DTYPE_t[:, ::1] xfactors, yfactors, zfactors
    cdef vector[LatticeShell] shells

    @cython.boundscheck(CYDEBUG)
    @cython.wraparound(CYDEBUG)
    @cython.initializedcheck(CYDEBUG)
    @cython.nonecheck(CYDEBUG)
    cdef prepare(self, tuple shells, DTYPE_t[:] logmxcoeff, xvals, yvals, zvals):
        """Tabulate the shells that reach the grid. Subclasses call this once."""
        # Keep private copies, since the tables only match these axes.
        self.x = np.array(xvals, dtype=DTYPE)
        self.y = np.array(yvals, dtype=DTYPE)
        self.z = np.array(zvals, dtype=DTYPE)
        cdef GridBlock grid
        grid.x0 = grid.y0 = grid.z0 = 0
        grid.nx, grid.ny, grid.nz = self.x.shape[0], self.y.shape[0], self.z.shape[0]
        if not (grid.nx and grid.ny and grid.nz):
            return
        grid.xbounds = axis_bounds(&self.x[0], grid.nx)
        grid.ybounds = axis_bounds(&self.y[0], grid.ny)
        grid.zbounds = axis_bounds(&self.z[0], grid.nz)
        cdef Py_ssize_t ish, iexp, ix, nprimitives = 0
        cdef LatticeShell item
        cdef Shell sh
        owners = []
        for ish in range(len(shells)):
            sh = shells[ish]
            item.X, item.Y, item.Z = sh.X, sh.Y, sh.Z
            item.cutoff = sh.logthr + sh.screen_log_weight * logmxcoeff[ish]
            if squared_distance(&item, &grid) >= item.cutoff:
                continue
            item.l, item.start = sh.l, sh.start
            item.row, item.nprimitives = nprimitives, sh.exponent_view.shape[0]
            nprimitives += item.nprimitives
            self.shells.push_back(item)
            owners.append(sh)
        if not owners:
            return
        self.xfactors = np.empty((nprimitives, grid.nx), dtype=DTYPE)
        self.yfactors = np.empty((nprimitives, grid.ny), dtype=DTYPE)
        self.zfactors = np.empty((nprimitives, grid.nz), dtype=DTYPE)
        for ish in range(len(owners)):
            sh, item = owners[ish], self.shells[ish]
            fill_factors(&self.xfactors[item.row, 0], &self.x[0], grid.nx, item.X, &sh.exponent_view[0], item.nprimitives)
            fill_factors(&self.yfactors[item.row, 0], &self.y[0], grid.ny, item.Y, &sh.exponent_view[0], item.nprimitives)
            fill_factors(&self.zfactors[item.row, 0], &self.z[0], grid.nz, item.Z, &sh.exponent_view[0], item.nprimitives)
            # Contraction coefficients multiply the x factors.
            for iexp in range(item.nprimitives):
                for ix in range(grid.nx):
                    self.xfactors[item.row + iexp, ix] *= sh.radial_view[iexp]

    @cython.boundscheck(CYDEBUG)
    @cython.wraparound(CYDEBUG)
    @cython.initializedcheck(CYDEBUG)
    @cython.nonecheck(CYDEBUG)
    cdef GridBlock window(self, start, stop) except *:
        """Check the index ranges of a block and find its bounds."""
        cdef GridBlock block
        cdef Py_ssize_t x1, y1, z1
        block.x0, block.y0, block.z0 = start
        x1, y1, z1 = stop
        if not (0 <= block.x0 <= x1 <= self.x.shape[0] and 0 <= block.y0 <= y1 <= self.y.shape[0]
                and 0 <= block.z0 <= z1 <= self.z.shape[0]):
            raise ValueError("Block lies outside the grid")
        block.nx, block.ny, block.nz = x1 - block.x0, y1 - block.y0, z1 - block.z0
        if block.nx and block.ny and block.nz:
            block.xbounds = axis_bounds(&self.x[block.x0], block.nx)
            block.ybounds = axis_bounds(&self.y[block.y0], block.ny)
            block.zbounds = axis_bounds(&self.z[block.z0], block.nz)
        return block


cdef class OrbitalLattice(ShellLattice):
    """One orbital on a fixed rectilinear grid."""
    cdef DTYPE_t[::1] coeff
    cdef bint sorted_z

    def __cinit__(self, OrbitalCalculater orbital not None, xvals, yvals, zvals):
        self.coeff = orbital._coeff_c
        self.prepare(orbital.shells, orbital.logmxcoeff, xvals, yvals, zvals)
        steps = np.diff(self.z)
        self.sorted_z = bool(np.all(steps >= 0) or np.all(steps <= 0))

    def block(self, start, stop):
        """Values at the grid points start <= index < stop, indexed [x, y, z]."""
        cdef GridBlock block = self.window(start, stop)
        out = np.zeros((block.nx, block.ny, block.nz), dtype=DTYPE)
        if not out.size or not self.shells.size():
            return out
        cdef DTYPE_t[:, :, ::1] values = out
        cdef DTYPE_t[::1] work = np.empty(2*block.nz, dtype=DTYPE)
        with nogil:
            self.add_shells(&block, &values[0, 0, 0], &work[0], &work[block.nz])
        return out

    @cython.boundscheck(CYDEBUG)
    @cython.wraparound(CYDEBUG)
    @cython.initializedcheck(CYDEBUG)
    @cython.nonecheck(CYDEBUG)
    cdef void add_shells(self, const GridBlock* block, DTYPE_t* target, DTYPE_t* radial, DTYPE_t* dz) noexcept nogil:
        cdef Py_ssize_t ish, ix, iy, iz, iexp, first, last
        cdef float dx, dy, left, weight
        cdef float angular[5]
        cdef const DTYPE_t* zfactor
        cdef const LatticeShell* sh
        for ish in range(<Py_ssize_t>self.shells.size()):
            sh = &self.shells[ish]
            if squared_distance(sh, block) >= sh.cutoff:
                continue
            for iz in range(block.nz):
                dz[iz] = self.z[block.z0+iz] - sh.Z
            for ix in range(block.nx):
                dx = self.x[block.x0+ix] - sh.X
                for iy in range(block.ny):
                    dy = self.y[block.y0+iy] - sh.Y
                    left = sh.cutoff - dx*dx - dy*dy
                    if left <= 0:
                        continue
                    # Only the ends of a sorted axis lie outside the cutoff.
                    first, last = 0, block.nz
                    while first < last and dz[first]*dz[first] >= left:
                        first += 1
                    while last > first and dz[last-1]*dz[last-1] >= left:
                        last -= 1
                    if first == last:
                        continue
                    zfactor = &self.zfactors[sh.row, block.z0]
                    weight = self.xfactors[sh.row, block.x0+ix] * self.yfactors[sh.row, block.y0+iy]
                    for iz in range(first, last):
                        radial[iz] = weight * zfactor[iz]
                    for iexp in range(1, sh.nprimitives):
                        zfactor = &self.zfactors[sh.row+iexp, block.z0]
                        weight = self.xfactors[sh.row+iexp, block.x0+ix] * self.yfactors[sh.row+iexp, block.y0+iy]
                        for iz in range(first, last):
                            radial[iz] += weight * zfactor[iz]
                    if not self.sorted_z:
                        for iz in range(first, last):
                            radial[iz] = radial[iz] if dz[iz]*dz[iz] < left else 0.
                    z_polynomial(sh.l, &self.coeff[sh.start], dx, dy, angular)
                    add_row(sh.l, angular, radial, dz, first, last, target + (ix*block.ny + iy)*block.nz)


cdef class DensityLattice(ShellLattice):
    """One density matrix on a fixed rectilinear grid."""
    cdef DTYPE_t[:, ::1] density

    def __cinit__(self, DensityCalculater density not None, xvals, yvals, zvals):
        self.density = density.density
        self.prepare(density.shells, density.logmxorb, xvals, yvals, zvals)

    def block(self, start, stop):
        """Values at the grid points start <= index < stop, indexed [x, y, z]."""
        cdef GridBlock block = self.window(start, stop)
        out = np.zeros((block.nx, block.ny, block.nz), dtype=DTYPE)
        cdef Py_ssize_t npoints = out.size
        cdef Py_ssize_t ish, nao = 0
        cdef vector[Py_ssize_t] active
        if not npoints:
            return out
        for ish in range(<Py_ssize_t>self.shells.size()):
            if squared_distance(&self.shells[ish], &block) < self.shells[ish].cutoff:
                active.push_back(ish)
                nao += (self.shells[ish].l+1)*(self.shells[ish].l+2)//2
        if not nao:
            return out

        # Large response/density grids would otherwise materialize two full
        # (active AOs × grid points) matrices. Keep complete z rows when possible.
        cdef Py_ssize_t capacity = max(1, _DENSITY_WORKSPACE_BYTES // (2 * sizeof(DTYPE_t) * nao))
        cdef Py_ssize_t bx, by, bz, ix, iy, iz
        if npoints > capacity:
            bz = min(block.nz, capacity)
            by = min(block.ny, capacity // bz)
            bx = min(block.nx, capacity // (by * bz))
            for ix in range(0, block.nx, bx):
                for iy in range(0, block.ny, by):
                    for iz in range(0, block.nz, bz):
                        out[ix:ix+bx, iy:iy+by, iz:iz+bz] = self.block(
                            (block.x0+ix, block.y0+iy, block.z0+iz),
                            (block.x0+min(ix+bx, block.nx), block.y0+min(iy+by, block.ny), block.z0+min(iz+bz, block.nz)))
            return out

        # Sum chi_i(r) D_ij chi_j(r) over the shells that reach this block.
        chi = np.empty((nao, npoints), dtype=DTYPE)
        matrix = np.empty((nao, nao), dtype=DTYPE)
        cdef DTYPE_t[:, ::1] chi_view = chi, matrix_view = matrix
        cdef DTYPE_t[::1] work = np.empty(5*npoints + 3*block.ny*block.nz, dtype=DTYPE)
        with nogil:
            self.fill_aos(&block, active, npoints, &chi_view[0, 0], &work[0])
            self.gather_density(active, nao, &matrix_view[0, 0])
        product = np.dot(matrix, chi)
        cdef const DTYPE_t[:, ::1] product_view = product
        cdef DTYPE_t[:, :, ::1] values = out
        with nogil:
            add_products(&chi_view[0, 0], &product_view[0, 0], nao, npoints, &values[0, 0, 0])
        return out

    @cython.boundscheck(CYDEBUG)
    @cython.wraparound(CYDEBUG)
    @cython.initializedcheck(CYDEBUG)
    @cython.nonecheck(CYDEBUG)
    cdef void fill_aos(self, const GridBlock* block, const vector[Py_ssize_t]& active, Py_ssize_t npoints,
            DTYPE_t* target, DTYPE_t* work) noexcept nogil:
        """Fill the (AO, point) rows of the active shells. AOs vanish beyond their cutoff.

        Blocks are only a few points wide. Working on arrays that span the block keeps
        the loops long enough to vectorize well.
        """
        cdef Py_ssize_t plane = block.ny*block.nz
        cdef DTYPE_t* offsets = work
        cdef DTYPE_t* squared = work + 3*npoints
        cdef DTYPE_t* radial = work + 4*npoints
        cdef DTYPE_t* yz = work + 5*npoints     # one factor or squared distance per y and z
        cdef DTYPE_t* yy = work + 5*npoints + plane
        cdef DTYPE_t* zz = work + 5*npoints + 2*plane
        cdef Py_ssize_t i, j, ix, iy, iz, iexp
        cdef float dx, dy, dz, weight, farthest
        cdef const DTYPE_t* zfactor
        cdef const LatticeShell* sh
        cdef const LatticeShell* previous = NULL
        for i in range(<Py_ssize_t>active.size()):
            sh = &self.shells[active[i]]
            # The shells of one atom are usually consecutive.
            if previous == NULL or sh.X != previous.X or sh.Y != previous.Y or sh.Z != previous.Z:
                for iy in range(block.ny):
                    dy = self.y[block.y0+iy] - sh.Y
                    for iz in range(block.nz):
                        dz = self.z[block.z0+iz] - sh.Z
                        yy[iy*block.nz + iz] = dy
                        zz[iy*block.nz + iz] = dz
                        yz[iy*block.nz + iz] = dy*dy + dz*dz
                for ix in range(block.nx):
                    dx = self.x[block.x0+ix] - sh.X
                    for j in range(plane):
                        offsets[ix*plane + j] = dx
                    for j in range(plane):
                        offsets[npoints + ix*plane + j] = yy[j]
                    for j in range(plane):
                        offsets[2*npoints + ix*plane + j] = zz[j]
                    for j in range(plane):
                        squared[ix*plane + j] = dx*dx + yz[j]
                farthest = 0
                for j in range(npoints):
                    farthest = max(farthest, squared[j])
            previous = sh

            for iexp in range(sh.nprimitives):
                zfactor = &self.zfactors[sh.row+iexp, block.z0]
                for iy in range(block.ny):
                    weight = self.yfactors[sh.row+iexp, block.y0+iy]
                    for iz in range(block.nz):
                        yz[iy*block.nz + iz] = weight * zfactor[iz]
                for ix in range(block.nx):
                    weight = self.xfactors[sh.row+iexp, block.x0+ix]
                    if iexp == 0:
                        for j in range(plane):
                            radial[ix*plane + j] = weight * yz[j]
                    else:
                        for j in range(plane):
                            radial[ix*plane + j] += weight * yz[j]
            if farthest >= sh.cutoff:
                # Every block has to drop the same points, or its faces would not match.
                for j in range(npoints):
                    radial[j] = radial[j] if squared[j] < sh.cutoff else 0.
            fill_components(sh.l, radial, offsets, npoints, target)
            target += npoints * ((sh.l+1)*(sh.l+2)//2)

    @cython.boundscheck(CYDEBUG)
    @cython.wraparound(CYDEBUG)
    @cython.initializedcheck(CYDEBUG)
    @cython.nonecheck(CYDEBUG)
    cdef void gather_density(self, const vector[Py_ssize_t]& active, Py_ssize_t nao, DTYPE_t* target) noexcept nogil:
        """Copy the rows and columns of the active shells."""
        cdef Py_ssize_t i, j, p, q, isize, jsize
        cdef const LatticeShell* ish
        cdef const LatticeShell* jsh
        for i in range(<Py_ssize_t>active.size()):
            ish = &self.shells[active[i]]
            isize = (ish.l+1)*(ish.l+2)//2
            for p in range(isize):
                for j in range(<Py_ssize_t>active.size()):
                    jsh = &self.shells[active[j]]
                    jsize = (jsh.l+1)*(jsh.l+2)//2
                    for q in range(jsize):
                        target[q] = self.density[ish.start+p, jsh.start+q]
                    target += jsize


@cython.boundscheck(CYDEBUG)
@cython.wraparound(CYDEBUG)
@cython.initializedcheck(CYDEBUG)
@cython.nonecheck(CYDEBUG)
cdef void add_products(const DTYPE_t* left, const DTYPE_t* right, Py_ssize_t rows, Py_ssize_t columns,
        DTYPE_t* target) noexcept nogil:
    """Sum the products of matching elements over the rows of two matrices."""
    cdef Py_ssize_t i, j
    for i in range(rows):
        for j in range(columns):
            target[j] += left[i*columns + j] * right[i*columns + j]


cdef class DensityCalculater:
    """Computes value of densities at real space points"""

    cdef:
        tuple shells
        np.ndarray density
        public double nelec
        np.ndarray logmxorb

    def __init__(self, list shells, np.ndarray[DTYPE_t, ndim=2] density, double nelec):
        if density is None or density.shape[0] != density.shape[1]:
            raise ValueError("Expected a square AO density matrix")
        if not np.isfinite(density).all():
            raise ValueError("Expected finite AO density coefficients")
        self.shells = checked_shells(shells, density.shape[0])
        self.density = density.copy(order="C")
        self.nelec = nelec
        weights = density_shell_weights(self.shells, self.density)
        self.logmxorb = np.log(np.maximum(weights, 1.e-30)).astype(DTYPE)

    def bounding_box(self, DTYPE_t thr=1.0e-5):
        """returns lower and upper limits of box (in bohr) that should fully contain density"""
        cdef:
            list p0, p1
            int ixyz

        # find lower bounds
        p0 = [np.min([sh.center[ixyz] - sh.bounding_box_size(thr, lmx)
               for sh, lmx in zip(self.shells, self.logmxorb)]) for ixyz in range(3)]

        # find upper bounds
        p1 = [np.max([sh.center[ixyz] + sh.bounding_box_size(thr, lmx)
               for sh, lmx in zip(self.shells, self.logmxorb)]) for ixyz in range(3)]

        return p0, p1

    cpdef DTYPE_t value(self, DTYPE_t x, DTYPE_t y, DTYPE_t z):
        """Sample the same screened AO contraction as a one-pixel density plane."""
        return self.plane_values(np.asarray([x], dtype=DTYPE), np.asarray([y], dtype=DTYPE), z)[0, 0]

    @cython.boundscheck(CYDEBUG)
    @cython.wraparound(CYDEBUG)
    @cython.initializedcheck(CYDEBUG)
    @cython.nonecheck(CYDEBUG)
    def plane_values(self, np.ndarray[DTYPE_t, ndim=1] xvals,
                    np.ndarray[DTYPE_t, ndim=1] yvals,
                    DTYPE_t z_a):
        if xvals is None or yvals is None:
            raise ValueError("Expected two plane axes")
        if not len(xvals) or not len(yvals):
            return np.zeros((len(xvals), len(yvals)), dtype=DTYPE)
        xvals, yvals = np.ascontiguousarray(xvals), np.ascontiguousarray(yvals)
        cdef:
            np.ndarray[DTYPE_t, ndim=2] out = np.zeros([len(xvals), len(yvals)], dtype=DTYPE)
            DTYPE_t[::1] oview = out.reshape(len(xvals) * len(yvals))
            Py_ssize_t i, j, ish, jsh, ixy
            Py_ssize_t nao = self.density.shape[0]
            np.ndarray[DTYPE_t, ndim=3, mode="c"] chivals = np.zeros([nao, len(xvals), len(yvals)], dtype=DTYPE)
            DTYPE_t[:,::1] chivals_f = chivals.reshape(nao, out.size)
            float[:,:] rho = self.density
            Shell ishell, jshell
            int nshls = len(self.shells)
            Py_ssize_t nxy = len(xvals) * len(yvals)
            Py_ssize_t istart, iend, jstart, jend

            bint[:] contributes = np.zeros([nshls], dtype=np.int32)
            bint cont

        for ish in range(nshls):
            ishell = self.shells[ish]
            istart = ishell.start
            iend = istart + ishell.size
            cont = ishell.compute_chi_plane(xvals, yvals, z_a, chivals[istart:iend],
                                  logmxcoeff=self.logmxorb[ish])
            contributes[ish] = cont

        for ish in range(nshls):
            if not contributes[ish]:
                continue
            ishell = self.shells[ish]
            istart = ishell.start
            iend = istart + ishell.size
            for jsh in range(nshls):
                if not contributes[jsh]:
                    continue

                jshell = self.shells[jsh]
                jstart = jshell.start
                jend = jstart + jshell.size
                for i in range(istart, iend):
                    for j in range(jstart, jend):
                        for ixy in range(nxy):
                            oview[ixy] = oview[ixy] + chivals_f[i,ixy] * chivals_f[j,ixy] * rho[i,j]
        return out

    @cython.boundscheck(CYDEBUG)
    @cython.wraparound(CYDEBUG)
    @cython.initializedcheck(CYDEBUG)
    @cython.nonecheck(CYDEBUG)
    cpdef box_values(self, np.ndarray[DTYPE_t, ndim=1] xvals,
                  np.ndarray[DTYPE_t, ndim=1] yvals,
                  np.ndarray[DTYPE_t, ndim=1] zvals):
        if xvals is None or yvals is None or zvals is None:
            raise ValueError("Expected three grid axes")
        return self.lattice(xvals, yvals, zvals).block((0, 0, 0), (len(xvals), len(yvals), len(zvals)))

    def lattice(self, xvals, yvals, zvals):
        """Prepare this density for evaluation in blocks of one rectilinear grid."""
        return DensityLattice(self, xvals, yvals, zvals)

    def isovalue_containing_proportion(self, list values=[0.90], DTYPE_t resolution=0.2*ang2bohr, tuple box=None):
        cdef:
            list p0, p1, npoints
            np.ndarray[DTYPE_t, ndim=1] xvals, yvals, zvals
            DTYPE_t dV
            np.ndarray boxvalues

        if box is None:
            p0, p1 = self.bounding_box(1e-7)
        else:
            p0, p1 = box

        npoints = [int(ceil((b - a)/resolution)) for a, b in zip(p0, p1)]

        xvals, yvals, zvals = [np.linspace(a, b, num=n, endpoint=True, dtype=DTYPE)
                              for a, b, n in zip(p0, p1, npoints)]
        dV = (xvals[1] - xvals[0]) * (yvals[1] - yvals[0]) * (zvals[1] - zvals[0])
        boxvalues = self.box_values(xvals, yvals, zvals).reshape(-1)

        return isovalue_containing_proportion(values, boxvalues, dV, square=False)
