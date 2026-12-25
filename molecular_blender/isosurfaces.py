# -*- coding: utf-8 -*-
#
#  Molecular Blender
#  Filename: isosurfaces.py
#  Copyright (C) 2017-2025 Shane Parker, Joshua Szekely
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
# pylint: disable=bad-whitespace,multiple-statements,line-too-long,invalid-name

"""
Drivers for isosurface construction from quantum chemistry
information. For the meat of the isosurface construction,
see marching_cube.py
"""

from concurrent.futures import ThreadPoolExecutor
from itertools import product
import numpy as np
import math
import os

from .scalar_fields import CubeField, ScalarField
from .constants import ang2bohr, bohr2ang
from . import marching_cube

# Older binaries and the Python mesher expose the list-returning interface.
marching_cube_box = getattr(marching_cube, 'marching_cube_arrays', marching_cube.marching_cube_box)
marching_cube_outline = marching_cube.marching_cube_outline

DTYPE = np.float32

def contour_triangles(data, isovalues):
    """Mesh each level in grid coordinates, with normals facing out of its lobe.

    Marching cubes winds every face toward larger values. That already faces out of
    a negative lobe, but into a positive one.
    """
    contours = []
    for level, triangles in zip(isovalues, marching_cube_box(data, isovalues)):
        triangles = np.asarray(triangles).reshape(-1, 3, 3)
        contours.append(triangles[:, ::-1] if level >= 0 else triangles)
    return contours


def transform_triangles(triangles, origin, axes):
    """Transforms and translates set of triangles to match input origin/axes"""
    if not len(triangles):
        return _joined([])
    coords = np.array(triangles, dtype=DTYPE)
    out = (np.dot(coords, axes) + origin).astype(DTYPE)
    if np.linalg.det(axes) < 0:
        # A left-handed grid reflects the mesh. Preserve the field's normal.
        out = out[:, ::-1, :]
    return out


def _winding(axes):
    """Step through the corners of (n, 3, 3) triangles that keeps their normals on these axes."""
    return -1 if np.linalg.det(axes) < 0 else 1


def _joined(parts):
    """One (triangles, corners, xyz) array from the pieces of a surface."""
    return np.concatenate(parts) if parts else np.empty((0, 3, 3), dtype=DTYPE)


def cube_isosurface(data, origin, axes, isovalues, name="cube", wm=None):
    """Return set of triangles from cube file"""
    triangle_sets = [{"isovalue": iso, "name" : name} for iso in isovalues]

    tri_list = contour_triangles(data, isovalues)

    for iiso in range(len(isovalues)):
        triangle_sets[iiso]["triangles"] = transform_triangles(
            tri_list[iiso], origin, axes)

    return triangle_sets


def molden_isosurface(orbital, isovalues, resolution, name="iso", wm=None, method="tiled", rough_resolution=0.6):
    """Return orbital triangles; resolution and rough_resolution are in angstrom."""
    p0, p1 = orbital.bounding_box(min([abs(x) for x in isovalues]) * 0.001)
    axes = np.eye(3, dtype=DTYPE) * bohr2ang
    lattice = getattr(orbital, 'lattice', None)
    block_sampler = (lambda *grid: lattice(*grid).block) if lattice else None

    return isosurface(p0, p1, resolution, isovalues, orbital.box_values, axes, name, wm,
                      method=method, rough_resolution=rough_resolution, block_sampler=block_sampler)


def field_isosurface(field: ScalarField, levels, resolution: float, name="iso", method="tiled"):
    """Contour a ScalarField on its angstrom bounds at the requested angstrom spacing."""
    if isinstance(field, CubeField):
        lattice = field.lattice
        return cube_isosurface(lattice['data'], lattice['origin'], lattice['axes'], levels, name)
    threshold = min((abs(x) for x in levels if x), default=0.01) * 0.001
    lo, hi = field.bounds(threshold)
    return isosurface(lo, hi, resolution, levels, field.grid, np.eye(3, dtype=DTYPE),
                      name, method=method, rough_resolution=0.6, search_resolution=0.2, units_per_angstrom=1.,
                      block_sampler=field.block_sampler)


def isosurface(p0, p1, resolution, isovalues, box_func, axes, name, wm=None, method="adaptive",
        rough_resolution=0.3, max_subdivide=16, *, search_resolution=None, units_per_angstrom=ang2bohr,
        block_sampler=None):
    """Sample Bohr-coordinate bounds with an angstrom target grid spacing.

    axes maps sampled coordinates to the output geometry. The low-level simple
    and adaptive routines continue to use grid counts and Bohr spacing directly.
    The tiled and adaptive methods prefer block_sampler to box_func (see ScalarField.block_sampler).
    The adaptive method looks for crossings at search_resolution, which decides how small
    a separate lobe it can find, and refines them in blocks of up to rough_resolution.
    """
    if method not in ('simple', 'adaptive', 'tiled'):
        raise ValueError("Isosurface method must be 'simple', 'adaptive' or 'tiled'")
    if not math.isfinite(resolution) or resolution <= 0:
        raise ValueError('Isosurface resolution must be finite and positive')
    if not math.isfinite(rough_resolution) or rough_resolution <= 0:
        raise ValueError('Rough resolution must be finite and positive')
    if search_resolution is None:
        search_resolution = rough_resolution
    if not math.isfinite(search_resolution) or search_resolution <= 0:
        raise ValueError('Search resolution must be finite and positive')

    if method == "adaptive":
        return isosurface_adaptive(p0, p1, rough_resolution*units_per_angstrom, resolution*units_per_angstrom,
                                  max_subdivide, isovalues, box_func, axes, name, wm, block_sampler,
                                  search_resolution*units_per_angstrom)
    npoints = [max(1, math.ceil((b-a)/(resolution*units_per_angstrom))) for a, b in zip(p0, p1)]
    if method == 'tiled':
        return isosurface_tiled(p0, p1, npoints, isovalues, box_func, axes, name, block_sampler)
    return isosurface_simple(p0, p1, npoints, isovalues, box_func, axes, name, wm)


def _thread_count():
    """Threads for compiled kernels. Like surface jobs, use none inside interactive Blender."""
    try:
        import bpy
    except ModuleNotFoundError:
        interactive = False
    else:
        interactive = not bpy.app.background
    return 1 if interactive else min(4, os.cpu_count() or 1)


def isosurface_tiled(p0, p1, counts, isovalues, box_func, axes, name, block_sampler=None):
    """Sample every grid point so even lobes inside a single coarse cell survive."""
    grid = [np.linspace(a, b, n + 1, dtype=DTYPE) for a, b, n in zip(p0, p1, counts)]
    step = (np.asarray(p1) - p0) / counts
    # Share one layer of samples between adjacent tiles; every cell belongs to
    # exactly one tile. Shell screening and marching cubes keep their native kernels.
    width = 32
    winding = _winding(axes)
    block, threadsafe = _sampler(grid, box_func, block_sampler)

    def mesh_tile(start):
        values = block(start, [min(i + width, n) + 1 for i, n in zip(start, counts)])
        low, high = values.min(), values.max()
        if not any(low <= level <= high for level in isovalues) or low == high:
            return ()
        return [((p0 + (triangles[:, ::winding] + start) * step) @ axes).astype(DTYPE)
                for triangles in contour_triangles(values, isovalues)]

    starts = list(product(*(range(0, n, width) for n in counts)))
    threads = min(_thread_count(), len(starts)) if threadsafe else 1
    if threads > 1:
        # map() keeps the tile order, so the mesh does not depend on the thread count.
        with ThreadPoolExecutor(threads) as pool:
            tiles = list(pool.map(mesh_tile, starts))
    else:
        tiles = list(map(mesh_tile, starts))
    return [{"isovalue": iso, "name": name, "triangles": _joined([tile[i] for tile in tiles if tile])}
            for i, iso in enumerate(isovalues)]


def _sampler(grid, box_func, block_sampler):
    """Return block(start, stop) for one grid, and whether threads may share it."""
    block = block_sampler(*grid) if block_sampler else None
    if block:
        return block, True
    return (lambda start, stop: box_func(*(axis[i:j] for axis, i, j in zip(grid, start, stop)))), False


def _share_edge_crossings(points, counts):
    """Give all crossings of one lattice edge the same position, in grid coordinates.

    Blocks can round a shared sample differently. That moves a crossing noticeably
    when its edge runs almost parallel to the surface, and would leave a gap.
    """
    corner = np.floor(points).astype(np.int64)
    inside = points != corner
    # A crossing lies strictly inside one edge, or on a lattice point (3).
    axis = np.where(inside.any(axis=-1), inside.argmax(axis=-1), 3)
    keys = np.ravel_multi_index((*np.moveaxis(corner, -1, 0), axis), (*(counts + 1), 4))
    _, first, inverse = np.unique(keys, return_index=True, return_inverse=True)
    return points.reshape(-1, 3)[first][inverse.reshape(keys.shape)]


def _crossing_cells(values, levels):
    """Indices of grid cells with a sampled crossing at any requested level."""
    corners = [values[tuple(slice(i, None if i else -1) for i in corner)]
               for corner in product((0, 1), repeat=3)]
    low, high = corners[0].copy(), corners[0].copy()
    for corner in corners[1:]:
        np.minimum(low, corner, out=low)
        np.maximum(high, corner, out=high)
    active = np.zeros(low.shape, dtype=bool)
    for level in levels:
        active |= (low <= level) & (level <= high) & (low != high)
    return np.argwhere(active)


def _search_cells(p0, p1, counts, divisions, levels, box_func, block_sampler):
    """Find the cells that a level crosses, dividing each axis of a cell for the search."""
    grid = [np.linspace(a, b, n + 1, dtype=DTYPE) for a, b, n in zip(p0, p1, counts * divisions)]
    block, _ = _sampler(grid, box_func, block_sampler)
    # Tiles of whole cells bound the memory for large molecules.
    width = max(1, 32 // divisions)
    found = []
    for start in product(*(range(0, n, width) for n in counts)):
        start = np.array(start)
        stop = np.minimum(start + width, counts)
        crossed = _crossing_cells(block(start * divisions, stop * divisions + 1), levels)
        if len(crossed):
            found.append(start + np.unique(crossed // divisions, axis=0))
    return np.concatenate(found) if found else []


def refinement_divisions(ratio, limit):
    """Divide each axis for the next pass, using the fewest passes that reach the ratio.

    The first pass takes the small factor. Dividing 20 into 2 × 10 samples a few
    thousand blocks, but 10 × 2 ends with a tiny block for every fine crossing.
    """
    passes = 1
    while limit**passes < max(ratio):
        passes += 1
    return -(-np.asarray(ratio) // limit**(passes - 1))


def isosurface_adaptive(p0, p1, resolution_start, resolution_end, max_subdivide, isovalues, box_func, axes, name,
        wm=None, block_sampler=None, resolution_search=None):
    """Refine coarse crossings, following each surface across sampled block faces."""
    if max_subdivide < 2:
        raise ValueError('Adaptive refinement requires at least two subdivisions')
    p0 = np.asarray(p0, dtype=float)
    extent = np.asarray(p1, dtype=float) - p0
    target = np.maximum(1, np.ceil(extent / resolution_end).astype(int))
    # A search below the target spacing would find lobes that the final mesh cannot show.
    search = min(resolution_start, max(resolution_search or resolution_start, resolution_end))
    # Large blocks are the fastest, but an intermediate pass between the search and the
    # target would sample them more coarsely than the search, and lose lobes that it found.
    for group in range(int(resolution_start / search + 1e-6), 0, -1):
        counts = np.maximum(1, np.ceil(extent / (group * search) - 1e-6).astype(int))
        if np.all(target <= counts * max_subdivide):
            break
    cells = _search_cells(p0, p1, counts, group, isovalues, box_func, block_sampler)
    surfaces = [{"isovalue": iso, "name": name, "triangles": _joined([])} for iso in isovalues]
    while len(cells):
        divisions = refinement_divisions((target + counts - 1) // counts, max_subdivide)
        fine_counts = counts * divisions
        final = np.all(fine_counts >= target)
        # Every block uses the same lattice, including its shared faces.
        grid = [np.linspace(a, b, n + 1, dtype=DTYPE) for a, b, n in zip(p0, p1, fine_counts)]
        block, _ = _sampler(grid, box_func, block_sampler)
        step = extent / fine_counts
        pending = [tuple(cell) for cell in cells]
        visited = set(pending)
        children = []
        meshes = [[] for _ in isovalues]
        while pending:
            cell = pending.pop()
            start = divisions * cell
            values = block(start, start + divisions + 1)
            # A lobe may cross a face twice between its coarse corners. Follow
            # fine crossings into every such neighbor, even beyond the outline.
            for axis in range(3):
                for side in (-1, 1):
                    index = cell[axis] + side
                    if not 0 <= index < counts[axis]:
                        continue
                    neighbor = cell[:axis] + (index,) + cell[axis+1:]
                    if neighbor in visited:
                        continue
                    face = values.take(0 if side < 0 else -1, axis=axis)
                    low, high = face.min(), face.max()
                    if low != high and any(low <= level <= high for level in isovalues):
                        pending.append(neighbor)
                        visited.add(neighbor)
            if final:
                for parts, triangles in zip(meshes, contour_triangles(values, isovalues)):
                    if len(triangles):
                        parts.append(triangles + start)
            else:
                children.extend(start + _crossing_cells(values, isovalues))
        if final:
            for surface, parts in zip(surfaces, meshes):
                if parts:
                    points = p0 + _share_edge_crossings(np.concatenate(parts), fine_counts) * step
                    surface["triangles"] = (points[:, ::_winding(axes)] @ axes).astype(DTYPE)
            break
        counts = fine_counts
        cells = children
    return surfaces


def isosurface_outline(p0, p1, nvoxels, isovalues, box_func, axes, name, wm=None):
    """Returns low resolution outline of an isosurface"""
    xvals, xstep = np.linspace(p0[0], p1[0], num=nvoxels[0]+1, retstep=True, endpoint=True, dtype=DTYPE)
    yvals, ystep = np.linspace(p0[1], p1[1], num=nvoxels[1]+1, retstep=True, endpoint=True, dtype=DTYPE)
    zvals, zstep = np.linspace(p0[2], p1[2], num=nvoxels[2]+1, retstep=True, endpoint=True, dtype=DTYPE)

    box_values = box_func(xvals, yvals, zvals)
    return marching_cube_outline(box_values, xvals, yvals, zvals, isovalues)


def isosurface_simple(p0, p1, nvoxels, isovalues, box_func, axes, name, wm=None):
    """Return set of triangles from function object in single pass algorithm"""
    triangle_sets = [{"isovalue": iso, "name" : name} for iso in isovalues]

    xvals, xstep = np.linspace(p0[0], p1[0], num=nvoxels[0]+1, retstep=True, endpoint=True, dtype=DTYPE)
    yvals, ystep = np.linspace(p0[1], p1[1], num=nvoxels[1]+1, retstep=True, endpoint=True, dtype=DTYPE)
    zvals, zstep = np.linspace(p0[2], p1[2], num=nvoxels[2]+1, retstep=True, endpoint=True, dtype=DTYPE)

    scaled_axes = np.array(axes, dtype=DTYPE) * np.array([xstep, ystep, zstep], dtype=DTYPE)[:, None]

    box_values = box_func(xvals, yvals, zvals)
    tri_list = contour_triangles(box_values, isovalues)

    origin = np.array(p0, dtype=DTYPE) @ axes
    for iiso in range(len(isovalues)):
        triangle_sets[iiso]["triangles"] = transform_triangles(
            tri_list[iiso], origin, scaled_axes)

    return triangle_sets
