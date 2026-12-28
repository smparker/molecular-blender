"""Tests for compute_ao implementations (pure Python and Cython)"""

import math
import os
import unittest
import numpy as np

import molecular_blender.compute_ao_py as ao_py

try:
    import molecular_blender.compute_ao_cy as ao_cy
    HAS_CYTHON_AO = True
except ImportError:
    HAS_CYTHON_AO = False

from molecular_blender.constants import ang2bohr

EXAMPLES = os.path.join(os.path.dirname(__file__), "../examples")


# -- gamma2n (python only) --

class TestShellBounds(unittest.TestCase):
    def test_s_shell_has_nonzero_bounds(self):
        shell = ao_py.Shell(np.zeros(3), 0, [0.2], [1.0])
        threshold = 1e-5
        radius = shell.bounding_box_size(threshold)
        self.assertGreater(radius, 0)
        expected = np.sqrt(np.log(shell.mxnorm / threshold) / 0.2)
        self.assertAlmostEqual(radius, expected)

    @unittest.skipUnless(HAS_CYTHON_AO, 'requires compiled AO backend')
    def test_bounds_match_cython_for_s_through_g(self):
        for angular in range(5):
            with self.subTest(angular=angular):
                center = np.zeros(3, dtype=np.float32)
                exponents = np.array([0.2], dtype=np.float32)
                coefficients = np.array([1.0], dtype=np.float32)
                python = ao_py.Shell(center, angular, exponents, coefficients)
                cython = ao_cy.Shell(center, angular, exponents, coefficients, 0)
                self.assertAlmostEqual(python.bounding_box_size(1e-5),
                                       cython.bounding_box_size(1e-5), places=5)

class TestGamma2n(unittest.TestCase):
    def test_gamma2n_1(self):
        assert abs(ao_py.gamma2n_impl(1) - np.sqrt(np.pi)) < 1e-10

    def test_gamma2n_2(self):
        assert ao_py.gamma2n_impl(2) == 1

    def test_gamma2n_4(self):
        assert abs(ao_py.gamma2n_impl(4) - 1.0) < 1e-10

    def test_gamma2n_negative_raises(self):
        with self.assertRaises(Exception):
            ao_py.gamma2n_impl(0)

    def test_gamma2n_array(self):
        result = ao_py.gamma2n(np.array([1.0, 2.0, 4.0]))
        assert abs(result[0] - np.sqrt(np.pi)) < 1e-10
        assert abs(result[1] - 1.0) < 1e-10


# -- gaussian_overlap (python only) --

class TestGaussianOverlap(unittest.TestCase):
    def test_phase_overlap_includes_displacement_and_sign(self):
        from molecular_blender.orbitals import sampled_orbital_overlap
        exponent = np.array([0.8], dtype=np.float32)
        coefficient = np.ones(1, dtype=np.float32)
        for backend in ([ao_py, ao_cy] if HAS_CYTHON_AO else [ao_py]):
            with self.subTest(backend=backend.__name__):
                def field(x, sign):
                    center = np.array([x, 0, 0], dtype=np.float32)
                    shell = backend.Shell(center, 0, exponent, coefficient, 0)
                    return backend.OrbitalCalculater([shell], sign * coefficient)
                overlap = sampled_orbital_overlap(field(0., 1), field(1.2, -1))
                self.assertAlmostEqual(overlap, -np.exp(-0.8 * 1.2**2 / 2), places=5)

    def test_s_overlap(self):
        center = np.array([0.0, 0.0, 0.0])
        olap = ao_py.gaussian_overlap(center, 1.0, [0, 0, 0], center, 1.0, [0, 0, 0])
        expected = (np.pi / 2.0) ** 1.5
        assert abs(olap - expected) < 1e-5

    def test_p_overlap(self):
        center = np.array([0.0, 0.0, 0.0])
        olap = ao_py.gaussian_overlap(center, 1.0, [1, 0, 0], center, 1.0, [1, 0, 0])
        expected = (np.pi / 2.0) ** 1.5 / 4.0
        assert abs(olap - expected) < 1e-5

    def test_overlap_symmetry(self):
        center = np.array([0.0, 0.0, 0.0])
        olap_xy = ao_py.gaussian_overlap(center, 1.5, [1, 0, 0], center, 2.0, [0, 1, 0])
        olap_yx = ao_py.gaussian_overlap(center, 2.0, [0, 1, 0], center, 1.5, [1, 0, 0])
        assert abs(olap_xy - olap_yx) < 1e-10

    def test_odd_angular_zero(self):
        center = np.array([0.0, 0.0, 0.0])
        olap = ao_py.gaussian_overlap(center, 1.0, [1, 0, 0], center, 1.0, [0, 0, 0])
        assert olap == 0.0


# -- polynomial functions (python only) --

class TestPolynomials(unittest.TestCase):
    def test_s(self):
        result = ao_py.polynomial_s(1.0, 2.0, 3.0)
        assert result[0] == 1.0

    def test_p(self):
        result = ao_py.polynomial_p(1.0, 2.0, 3.0)
        np.testing.assert_array_equal(result, [1.0, 2.0, 3.0])

    def test_d(self):
        result = ao_py.polynomial_d(1.0, 0.0, 0.0)
        assert result[0] == 1.0  # xx
        assert result[1] == 0.0  # yy

    def test_f(self):
        result = ao_py.polynomial_f(1.0, 0.0, 0.0)
        assert result[0] == 1.0  # xxx
        assert result[1] == 0.0  # yyy

    def test_g(self):
        result = ao_py.polynomial_g(1.0, 0.0, 0.0)
        assert result[0] == 1.0  # xxxx
        assert result[1] == 0.0  # yyyy

    def test_plane_polynomial_s(self):
        xx = np.array([[1.0, 2.0], [3.0, 4.0]])
        yy = np.array([[1.0, 2.0], [3.0, 4.0]])
        result = ao_py.plane_polynomial_s(xx, yy, 0.0)
        assert result.shape == (1, 2, 2)
        np.testing.assert_array_equal(result[0], np.ones((2, 2)))

    def test_plane_polynomial_p(self):
        xx = np.array([[1.0, 2.0], [3.0, 4.0]])
        yy = np.array([[5.0, 6.0], [7.0, 8.0]])
        result = ao_py.plane_polynomial_p(xx, yy, 1.0)
        assert result.shape[0] == 3
        np.testing.assert_array_equal(result[0], xx)
        np.testing.assert_array_equal(result[1], yy)


# -- Shell class (parametrized over implementations) --

class _TestShellMixin:
    def _make_s_shell(self):
        center = np.array([0.0, 0.0, 0.0], dtype=np.float32)
        exponents = np.array([1.0], dtype=np.float32)
        coeffs = np.array([1.0], dtype=np.float32)
        return self.ao.Shell(center, 0, exponents, coeffs, start=0)

    def _make_p_shell(self):
        center = np.array([0.0, 0.0, 0.0], dtype=np.float32)
        exponents = np.array([1.0], dtype=np.float32)
        coeffs = np.array([1.0], dtype=np.float32)
        return self.ao.Shell(center, 1, exponents, coeffs, start=0)

    def test_s_shell_size(self):
        sh = self._make_s_shell()
        assert sh.size == 1

    def test_p_shell_size(self):
        sh = self._make_p_shell()
        assert sh.size == 3

    def test_d_shell_size(self):
        center = np.array([0.0, 0.0, 0.0], dtype=np.float32)
        sh = self.ao.Shell(center, 2, np.array([1.0], dtype=np.float32),
                           np.array([1.0], dtype=np.float32), start=0)
        assert sh.size == 6

    def test_bounding_box_size_p(self):
        sh = self._make_p_shell()
        bb = sh.bounding_box_size(1e-6)
        assert bb > 0

    def test_large_coefficient_preserves_s_p_d_tails(self):
        for l in range(3):
            with self.subTest(l=l):
                shell = self.ao.Shell([0., 0., 0.], l, [.2], [1.], 0, denorm=False)
                coeff = np.zeros(shell.size, dtype=np.float32)
                coeff[0] = 64  # first Cartesian term is x^l
                orbital = self.ao.OrbitalCalculater([shell], coeff)
                reference = 64 * 9**l * np.exp(-.2 * 9**2)
                self.assertGreater(reference, 1e-6)
                np.testing.assert_allclose(orbital.value(9., 0., 0.), reference, rtol=3e-6)


class TestShellPy(_TestShellMixin, unittest.TestCase):
    def setUp(self):
        self.ao = ao_py

    def test_s_value_at_origin_py(self):
        """s-shell value at origin should equal the denormalized coefficient."""
        sh = self._make_s_shell()
        val = sh.value(0.0, 0.0, 0.0)
        expected = 1.0 / np.sqrt((np.pi / 2.0) ** 1.5)
        assert abs(val[0] - expected) < 1e-4

    def test_s_value_decays_py(self):
        """s-shell value should decay with distance from center."""
        sh = self._make_s_shell()
        val_origin = sh.value(0.0, 0.0, 0.0)
        val_near = sh.value(0.5, 0.0, 0.0)
        assert abs(val_near[0]) < abs(val_origin[0])

    def test_p_value_at_origin_py(self):
        """p-shell value at its center should be zero (all angular terms vanish)."""
        sh = self._make_p_shell()
        val = sh.value(0.0, 0.0, 0.0)
        for v in val:
            assert abs(v) < 1e-10

    def test_p_value_symmetry_py(self):
        """p_x at (d,0,0) should equal p_y at (0,d,0) and p_z at (0,0,d)."""
        sh = self._make_p_shell()
        d = 0.5
        val_x = sh.value(d, 0.0, 0.0)
        val_y = sh.value(0.0, d, 0.0)
        val_z = sh.value(0.0, 0.0, d)
        assert abs(val_x[0] - val_y[1]) < 1e-6
        assert abs(val_x[0] - val_z[2]) < 1e-6

    def test_s_value_far_away_py(self):
        sh = self._make_s_shell()
        val = sh.value(100.0, 100.0, 100.0)
        assert val is None


@unittest.skipUnless(HAS_CYTHON_AO, "Cython compute_ao not available")
class TestShellCy(_TestShellMixin, unittest.TestCase):
    def setUp(self):
        self.ao = ao_cy

    def test_s_value_at_origin_cy(self):
        """Cython s-shell value at origin should match Python implementation."""
        center = np.array([0.0, 0.0, 0.0], dtype=np.float32)
        sh_cy = ao_cy.Shell(center, 0, np.array([1.0], dtype=np.float32),
                            np.array([1.0], dtype=np.float32), start=0)
        sh_py = ao_py.Shell(center, 0, np.array([1.0], dtype=np.float32),
                            np.array([1.0], dtype=np.float32), start=0)
        coeff = np.array([1.0], dtype=np.float32)
        val_cy = sh_cy.value(0.0, 0.0, 0.0, coeff)
        val_py = sh_py.value(0.0, 0.0, 0.0)
        assert abs(val_cy - val_py[0]) < 1e-4

    def test_s_value_far_away_cy(self):
        """Cython returns 0.0 instead of None for screened-out shells."""
        center = np.array([0.0, 0.0, 0.0], dtype=np.float32)
        sh = ao_cy.Shell(center, 0, np.array([1.0], dtype=np.float32),
                         np.array([1.0], dtype=np.float32), start=0)
        coeff = np.array([1.0], dtype=np.float32)
        val = sh.value(100.0, 100.0, 100.0, coeff)
        assert val is None or val == 0.0


# -- Shell plane_values (python only, different API in cython) --

class TestShellPlaneValues(unittest.TestCase):
    def test_s_plane_matches_pointwise(self):
        """plane_values should be consistent with value() at each grid point."""
        center = np.array([0.0, 0.0, 0.0], dtype=np.float32)
        sh = ao_py.Shell(center, 0, np.array([1.0], dtype=np.float32),
                         np.array([1.0], dtype=np.float32), start=0)
        xs = np.array([0.0, 0.5, 1.0], dtype=np.float32)
        ys = np.array([0.0, 0.5], dtype=np.float32)
        xx, yy = np.meshgrid(xs, ys, indexing='ij')
        z = 0.0
        result = sh.plane_values(xx, yy, z)
        assert result.shape == (1, 3, 2)
        for i, x in enumerate(xs):
            for j, y in enumerate(ys):
                point_val = sh.value(float(x), float(y), z)
                assert point_val is not None
                assert abs(result[0, i, j] - point_val[0]) < 1e-5

    def test_p_plane_matches_pointwise(self):
        """p-shell plane_values should match pointwise value() calls."""
        center = np.array([0.0, 0.0, 0.0], dtype=np.float32)
        sh = ao_py.Shell(center, 1, np.array([1.0], dtype=np.float32),
                         np.array([1.0], dtype=np.float32), start=0)
        xs = np.array([-0.5, 0.0, 0.5], dtype=np.float32)
        ys = np.array([-0.5, 0.5], dtype=np.float32)
        xx, yy = np.meshgrid(xs, ys, indexing='ij')
        z = 0.3
        result = sh.plane_values(xx, yy, z)
        assert result.shape == (3, 3, 2)
        for i, x in enumerate(xs):
            for j, y in enumerate(ys):
                point_val = sh.value(float(x), float(y), z)
                if point_val is not None:
                    for k in range(3):
                        assert abs(result[k, i, j] - point_val[k]) < 1e-5

    def test_far_plane_is_none(self):
        center = np.array([0.0, 0.0, 0.0], dtype=np.float32)
        sh = ao_py.Shell(center, 0, np.array([10.0], dtype=np.float32),
                         np.array([1.0], dtype=np.float32), start=0)
        xx = np.full((2, 2), 100.0, dtype=np.float32)
        yy = np.full((2, 2), 100.0, dtype=np.float32)
        result = sh.plane_values(xx, yy, 100.0)
        assert result is None


# -- OrbitalCalculater (python only; cython doesn't export MOData) --

class TestOrbitalCalculater(unittest.TestCase):
    def setUp(self):
        from molecular_blender.importers import molecule_from_file
        geo = molecule_from_file(os.path.join(EXAMPLES, "water-sto-3g.molden"), {})
        modata = ao_py.MOData.from_dict(geo)
        self.orbital = modata.get_orbital(2)

    def test_value_at_point(self):
        val = self.orbital.value(0.0, 0.0, 0.0)
        assert isinstance(val, float)

    def test_bounding_box(self):
        p0, p1 = self.orbital.bounding_box()
        assert all(p0[i] < p1[i] for i in range(3))

    def test_box_values_shape(self):
        xyz = np.linspace(-2, 2, 5, dtype=np.float32)
        box = self.orbital.box_values(xyz, xyz, xyz)
        assert box.shape == (5, 5, 5)

    def test_plane_values_shape(self):
        xy = np.linspace(-2, 2, 5, dtype=np.float32)
        plane = self.orbital.plane_values(xy, xy, 0.0)
        assert plane.shape == (5, 5)


# -- DensityCalculater (python only) --

class TestDensityCalculater(unittest.TestCase):
    def setUp(self):
        from molecular_blender.importers import molecule_from_file
        geo = molecule_from_file(os.path.join(EXAMPLES, "fake-atom.molden"), {})
        modata = ao_py.MOData.from_dict(geo)
        self.density = modata.get_density()

    def test_value_at_point(self):
        val = self.density.value(0.0, 0.0, 0.0)
        assert val > 0

    def test_bounding_box(self):
        p0, p1 = self.density.bounding_box()
        assert all(p0[i] < p1[i] for i in range(3))

    def test_box_values_shape(self):
        xyz = np.linspace(-5, 5, 8, dtype=np.float32)
        box = self.density.box_values(xyz, xyz, xyz)
        assert box.shape == (8, 8, 8)

    def test_plane_values_shape(self):
        xy = np.linspace(-5, 5, 8, dtype=np.float32)
        plane = self.density.plane_values(xy, xy, 0.0)
        assert plane.shape == (8, 8)


class TestContainmentSampling(unittest.TestCase):
    backends = (ao_py, ao_cy) if HAS_CYTHON_AO else (ao_py,)
    exponents, populations = (40., .25), (2., 4.)  # a sharp core inside a diffuse valence shell

    def atom(self, backend, integral=None):
        shells = [backend.Shell(np.zeros(3, dtype=np.float32), 0, np.array([exponent], dtype=np.float32),
                                np.ones(1, dtype=np.float32), i) for i, exponent in enumerate(self.exponents)]
        return backend.DensityCalculater(shells, np.diag(self.populations).astype(np.float32), 6., integral=integral)

    def enclosed(self, isovalue):
        """Exact share of the electrons above the isovalue of this spherical density."""
        shells = [(n, 2 * a) for n, a in zip(self.populations, self.exponents)]
        inner, outer = 0., 20.
        for _ in range(60):
            r = (inner + outer) / 2
            density = sum(n * (b / math.pi)**1.5 * math.exp(-b * r * r) for n, b in shells)
            inner, outer = (r, outer) if density > isovalue else (inner, r)
        return sum(n * (math.erf(math.sqrt(b) * r) - 2 * r * math.sqrt(b / math.pi) * math.exp(-b * r * r))
                   for n, b in shells) / 6.

    def test_known_integral_encloses_the_requested_share_at_any_spacing(self):
        fractions = [.5, .75, .9]
        for backend in self.backends:
            errors = {None: [], 6.: []}
            for integral, seen in errors.items():
                density = self.atom(backend, integral)
                for spacing in (.17, .18, .19, .20, .21, .22):
                    levels = density.isovalue_containing_proportion(fractions, resolution=spacing * ang2bohr)
                    seen.append(max(abs(self.enclosed(v) - f) for v, f in zip(levels, fractions)))
            with self.subTest(backend=backend.__name__):
                self.assertLess(max(errors[6.]), .04)
                self.assertGreater(max(errors[None]), .4)

    def test_box_fractions_refer_to_the_box(self):
        box = ([-1.] * 3, [1.] * 3)
        for backend in self.backends:
            with self.subTest(backend=backend.__name__):
                known, unknown = (self.atom(backend, integral).isovalue_containing_proportion([.5], box=box)
                                  for integral in (6., None))
                self.assertEqual(known, unknown)

    def test_inputs(self):
        corners = [[-3.] * 3, [3.] * 3]
        for backend in self.backends:
            density = self.atom(backend, 6.)
            shell = backend.Shell(np.zeros(3, dtype=np.float32), 0, np.ones(1, dtype=np.float32),
                                  np.ones(1, dtype=np.float32), 0)
            for field in (density, backend.OrbitalCalculater([shell], np.ones(1, dtype=np.float32))):
                with self.subTest(backend=backend.__name__, field=type(field).__name__):
                    expected = field.isovalue_containing_proportion([.5, -.9], box=corners)
                    for values in ((.5, -.9), np.array([.5, -.9])):
                        for box in (tuple(corners), tuple(map(tuple, corners)), np.array(corners),
                                    tuple(map(np.array, corners))):
                            self.assertEqual(field.isovalue_containing_proportion(values, box=box), expected)
                    # One step along every axis samples the middle of the box.
                    level, = field.isovalue_containing_proportion([.5], box=corners, resolution=10.)
                    self.assertAlmostEqual(level / field.value(0., 0., 0.), 1., places=5)
                    for box in (corners[::-1], [[0.] * 3] * 2, [[0.] * 2, [1.] * 2], corners[:1], [[np.nan] * 3, [3.] * 3], 3.):
                        with self.assertRaises(ValueError):
                            field.isovalue_containing_proportion([.5], box=box)
                    for resolution in (0., -1., float('nan')):
                        with self.assertRaises(ValueError):
                            field.isovalue_containing_proportion([.5], resolution=resolution)


def diffuse_fields(backend):
    alpha = np.array([1., 0., 0., 0.], dtype=np.float32)
    beta = np.array([0., 1., 0., 0.], dtype=np.float32)
    spin = np.outer(alpha, alpha) - .5 * np.outer(beta, beta)
    shells = [backend.Shell(np.array([x, 0, 0], dtype=np.float32), angular,
                            np.array([exp], dtype=np.float32), np.ones(1, dtype=np.float32), start)
              for x, angular, exp, start in ((-1., 0, .055, 0), (1., 1, .08, 1))]
    return [backend.OrbitalCalculater(shells, beta), backend.DensityCalculater(shells, spin, 1.5)]


class TestFractionalDensity(unittest.TestCase):
    def test_public_calculator_aliases(self):
        from molecular_blender import compute_ao
        self.assertIs(compute_ao.DensityCalculator, compute_ao.DensityCalculater)
        self.assertIs(compute_ao.OrbitalCalculator, compute_ao.OrbitalCalculater)

    @unittest.skipUnless(HAS_CYTHON_AO, 'requires compiled AO backend')
    def test_diffuse_open_shell_grid_and_containment_match(self):
        axes = [np.linspace(-10, 10, size, dtype=np.float32) for size in (17, 15, 13)]
        results = []
        for backend in (ao_py, ao_cy):
            fields = diffuse_fields(backend)
            result = []
            for field in fields:
                grid = field.box_values(*axes)
                self.assertEqual(grid.shape, (17, 15, 13))
                self.assertTrue(grid.flags.c_contiguous)
                self.assertLess(grid.min(), 0)
                self.assertGreater(grid.max(), 0)
                np.testing.assert_allclose(grid[:, :, 5], field.plane_values(*axes[:2], axes[2][5]), atol=1e-6)
                self.assertAlmostEqual(grid[6, 7, 5], field.value(axes[0][6], axes[1][7], axes[2][5]), places=6)
                self.assertAlmostEqual(grid[0, 0, 0], field.value(axes[0][0], axes[1][0], axes[2][0]), places=7)
                levels = field.isovalue_containing_proportion([.5, -.5], resolution=.7,
                                                              box=([-10.]*3, [10.]*3))
                result.append((grid, levels))
            results.append(result)
        for (grid_a, levels_a), (grid_b, levels_b) in zip(*results):
            np.testing.assert_allclose(grid_a, grid_b, atol=2e-6)
            np.testing.assert_allclose(levels_a, levels_b, rtol=2e-4, atol=1e-6)

    @unittest.skipUnless(HAS_CYTHON_AO, 'requires compiled AO backend')
    def test_signed_lobes_match_on_finished_blender_meshes(self):
        try:
            import bpy
            from molecular_blender import marching_cube_cy
        except ImportError:
            self.skipTest('requires Blender and the compiled mesher')
        from mathutils.kdtree import KDTree
        from unittest.mock import patch
        from molecular_blender import isosurfaces, marching_cube_py
        from molecular_blender.plotter import field_geometry, create_surface_mesh_data
        resolution = .23
        results = []
        for backend, marcher in ((ao_py, marching_cube_py), (ao_cy, marching_cube_cy)):
            shapes = []
            for field, level, method in zip(diffuse_fields(backend), (.038, .0015), ('tiled', 'adaptive')):
                with patch.object(isosurfaces, 'marching_cube_box', marcher.marching_cube_box):
                    surfaces = isosurfaces.molden_isosurface(field, [level, -level], resolution, method=method)
                for surface in surfaces:
                    mesh = create_surface_mesh_data('Parity', *field_geometry(surface, resolution), None)
                    try:
                        points = [v.co.copy() for v in mesh.vertices]
                        self.assertTrue(points, (backend, method, surface['isovalue']))
                        edges = np.array([p.vertices[:] for p in mesh.polygons])[:, [0, 1, 1, 2, 2, 0]]
                        edges, counts = np.unique(np.sort(edges.reshape(-1, 2), axis=1), axis=0, return_counts=True)
                        self.assertTrue(np.all(counts == 2), 'open or nonmanifold signed lobe')
                        adjacent = [set() for _ in points]
                        for u, v in edges:
                            adjacent[u].add(v)
                            adjacent[v].add(u)
                        unseen, components = set(range(len(points))), 0
                        while unseen:
                            components += 1
                            pending = [unseen.pop()]
                            while pending:
                                neighbors = adjacent[pending.pop()] & unseen
                                unseen.difference_update(neighbors)
                                pending.extend(neighbors)
                        shapes.append((points, components, len(mesh.polygons)))
                    finally:
                        bpy.data.meshes.remove(mesh)
            results.append(shapes)
        for (a, parts_a, faces_a), (b, parts_b, faces_b) in zip(*results):
            self.assertEqual((parts_a, faces_a), (parts_b, faces_b))
            for source, target in ((a, b), (b, a)):
                tree = KDTree(len(target))
                for i, point in enumerate(target):
                    tree.insert(point, i)
                tree.balance()
                self.assertLess(max(tree.find(p)[2] for p in source), 2e-5)

    @unittest.skipUnless(HAS_CYTHON_AO, 'requires compiled AO backend')
    def test_fractional_electron_count_and_density_match_python(self):
        coefficients = np.array([1.0], dtype=np.float32)
        density = np.array([[0.5]], dtype=np.float32)
        results = []
        xyz = np.linspace(-4, 4, 21, dtype=np.float32)
        for backend in (ao_py, ao_cy):
            shell = backend.Shell(np.zeros(3, dtype=np.float32), 0,
                                  coefficients, coefficients, 0)
            calculator = backend.DensityCalculater([shell], density, 0.5)
            self.assertEqual(calculator.nelec, 0.5)
            results.append(calculator.box_values(xyz, xyz, xyz))
        np.testing.assert_allclose(results[0], results[1], atol=1e-6)
        self.assertAlmostEqual(float(np.sum(results[1]) * (xyz[1]-xyz[0])**3), 0.5, places=4)


class TestDensityScreening(unittest.TestCase):
    def test_one_sided_coupling_in_signed_density(self):
        # A response matrix can couple a shell only through its column.
        matrix = np.array([[0., -3.], [0., 0.]], dtype=np.float32)
        x = np.array([0., 2., 4., 8.], dtype=np.float32)
        zero = np.zeros(1, dtype=np.float32)
        for backend in ([ao_py, ao_cy] if HAS_CYTHON_AO else [ao_py]):
            shells = [backend.Shell([0., 0., 0.], 0, [a], [1.], i, denorm=False)
                      for i, a in enumerate([.06, .12])]
            density = backend.DensityCalculater(shells, matrix, 0.)
            expected = -3 * np.exp(-.18 * x**2)
            with self.subTest(backend=backend.__name__):
                np.testing.assert_allclose(density.box_values(x, zero, zero)[:, 0, 0], expected, rtol=2.e-6)
                np.testing.assert_allclose(density.plane_values(x, zero, 0.)[:, 0], expected, rtol=2.e-6)
                np.testing.assert_allclose([density.value(v, 0., 0.) for v in x], expected, rtol=2.e-6)


@unittest.skipUnless(HAS_CYTHON_AO, 'requires compiled AO backend')
class TestNativeBuffers(unittest.TestCase):
    def test_strided_unsorted_and_empty_axes(self):
        x = np.array([30., 99., 1., 99., -1., 99., 30.], dtype=np.float32)[::2]
        y = np.arange(4, dtype=np.float32)[::-1]
        z = np.array([0., 2.], dtype=np.float32)
        for axes in (x, y, z):
            axes.flags.writeable = False
        for field in diffuse_fields(ao_cy):
            ref = np.array([[[field.value(i, j, k) for k in z] for j in y] for i in x])
            np.testing.assert_allclose(field.box_values(x, y, z), ref, atol=2.e-7)
            np.testing.assert_allclose(field.plane_values(x, y, z[0]), ref[:, :, 0], atol=2.e-7)
            self.assertEqual(field.box_values(x, y[:0], z).shape, (4, 0, 2))
            self.assertEqual(field.plane_values(x[:0], y, 0.).shape, (0, 4))
            with self.assertRaises((TypeError, ValueError)):
                field.box_values(None, y, z)

    def test_lattice_blocks_match_point_values_for_s_through_g(self):
        rng = np.random.default_rng(5)
        def shells(ao):
            start, out = 0, []
            for l, center in enumerate(centers):
                for exponents, weights in basis[l]:
                    out.append(ao.Shell(center, l, exponents, weights, start))
                    start += out[-1].size
            return out, start
        centers = rng.uniform(-1.5, 1.5, size=(5, 3))
        # One single-primitive and one contracted shell of each kind.
        basis = [[(rng.uniform(.3, .9, n), rng.uniform(.2, 1., n)) for n in (1, 3)] for _ in range(5)]
        native, nao = shells(ao_cy)
        coeff = rng.normal(size=nao).astype(np.float32)
        # An asymmetric matrix, as in a response density.
        matrix = rng.normal(size=(nao, nao)).astype(np.float32)
        points = [np.sort(rng.uniform(-5, 5, n)).astype(np.float32) for n in (9, 8, 11)]
        points[1] = points[1][::-1]
        for kind, source in (('OrbitalCalculater', coeff), ('DensityCalculater', matrix)):
            extra = () if source is coeff else (1.,)
            axes = [axis.copy() for axis in points]
            lattice = getattr(ao_cy, kind)(native, source, *extra).lattice(*axes)
            for axis in axes:
                axis.fill(np.nan)  # The lattice must not depend on the caller's arrays.
            reference = getattr(ao_py, kind)(shells(ao_py)[0], source, *extra)
            expected = np.array([[[reference.value(x, y, z) for z in points[2]] for y in points[1]] for x in points[0]])
            scale = np.abs(expected).max()
            for start, stop in (((0, 0, 0), (9, 8, 11)), ((2, 3, 4), (7, 8, 5)), ((8, 7, 0), (9, 8, 11))):
                with self.subTest(kind=kind, start=start, stop=stop):
                    window = tuple(slice(i, j) for i, j in zip(start, stop))
                    np.testing.assert_allclose(lattice.block(start, stop), expected[window], atol=2e-6*scale)
            self.assertEqual(lattice.block((1, 2, 3), (4, 2, 5)).shape, (3, 0, 2))
            for start, stop in (((0, 0, 0), (10, 8, 11)), ((-1, 0, 0), (2, 2, 2)), ((3, 0, 0), (2, 2, 2))):
                with self.subTest(kind=kind, start=start, stop=stop), self.assertRaisesRegex(ValueError, 'outside the grid'):
                    lattice.block(start, stop)

    def test_density_blocks_cut_shells_at_the_same_points(self):
        # Values vanish exactly beyond the cutoff, so neighboring blocks agree on shared faces.
        for l in (0, 1):
            shell = ao_cy.Shell([0., 0., 0.], l, [.5], [1.], 0)
            size = shell.size
            density = ao_cy.DensityCalculater([shell], np.eye(size, dtype=np.float32), 1.)
            axis = np.linspace(-9, 9, 73, dtype=np.float32)
            whole = density.lattice(axis, axis, axis).block((0, 0, 0), (73, 73, 73))
            self.assertTrue(np.any(whole == 0) and np.any(whole > 0))
            for start in ((0, 24, 24), (48, 36, 36), (12, 48, 24)):
                stop = [i + 13 for i in start]
                values = density.lattice(axis, axis, axis).block(start, stop)
                window = whole[tuple(map(slice, start, stop))]
                np.testing.assert_array_equal(values == 0, window == 0)
                np.testing.assert_allclose(values, window, rtol=1e-6)

    def test_unsorted_z_drops_every_sample_beyond_the_cutoff(self):
        # A cutoff of 0.1 makes the discarded values large enough to notice.
        z = np.array([0., 2., 0., -2., .5, 9., -.5], dtype=np.float32)
        zero = np.zeros(1, dtype=np.float32)
        for l in (0, 1):
            shell = ao_cy.Shell([0., 0., 0.], l, [1.], [1.], 0, thr=.1, denorm=False)
            ones = np.ones(shell.size, dtype=np.float32)
            for field in (ao_cy.OrbitalCalculater([shell], ones), ao_cy.DensityCalculater([shell], np.diag(ones), 1.)):
                for axis in (z, np.sort(z), np.sort(z)[::-1]):
                    with self.subTest(l=l, field=type(field).__name__, z=axis.tolist()):
                        expected = [field.value(0., 0., v) for v in axis]
                        self.assertIn(0., expected)
                        np.testing.assert_allclose(field.box_values(zero, zero, axis).ravel(), expected, atol=1e-7)

    def test_threads_share_a_lattice(self):
        from concurrent.futures import ThreadPoolExecutor
        from molecular_blender.importers import molecule_from_file
        from molecular_blender.orbitals import MOData
        model = MOData.from_dict(molecule_from_file(os.path.join(EXAMPLES, 'water-sto-3g.molden'), {}))
        axis = np.linspace(-6, 6, 65, dtype=np.float32)
        blocks = [((i, j, k), (i+17, j+17, k+17)) for i in (0, 16, 32, 48) for j in (0, 16, 32, 48) for k in (0, 48)]
        for name, field in (('orbital', model.get_orbital(model.homo())), ('density', model.get_density('density'))):
            lattice = field.lattice(axis, axis, axis)
            whole = lattice.block((0, 0, 0), (65, 65, 65))
            with self.subTest(name), ThreadPoolExecutor(8) as pool:
                results = list(pool.map(lambda block: lattice.block(*block), blocks*4))
                for (start, stop), values in zip(blocks*4, results):
                    np.testing.assert_allclose(values, whole[tuple(map(slice, start, stop))], atol=1e-7*max(1, whole.max()))

    def test_shell_storage_survives_caller_reuse(self):
        coefficients = np.array([2.], dtype=np.float32)
        shell = ao_cy.Shell([0., 0., 0.], 0, [.5], coefficients, 0, denorm=False)
        shells = [shell]
        orb = ao_cy.OrbitalCalculater(shells, coefficients)
        den = ao_cy.DensityCalculater(shells, coefficients.reshape(1, 1), 2.)
        shells.clear()
        coefficients.fill(0.)
        del shell
        zero = np.zeros(1, dtype=np.float32)
        for field, expected in [(orb, 4.), (den, 8.)]:
            self.assertEqual(field.value(0., 0., 0.), expected)
            self.assertEqual(field.box_values(zero, zero, zero).item(), expected)

    def test_reject_inconsistent_shell_and_output_sizes(self):
        for exps, coeff in [([], []), ([0.], [1.]), ([np.inf], [1.]), ([1., .5], [1.])]:
            with self.subTest(exps=exps), self.assertRaises(ValueError):
                ao_cy.Shell([0.] * 3, 1, exps, coeff, 0)
        sh = ao_cy.Shell([0.] * 3, 1, [1.], [1.], 0)
        two = np.ones(2, dtype=np.float32)
        with self.assertRaises(ValueError):
            ao_cy.OrbitalCalculater([sh], two)
        with self.assertRaises(ValueError):
            ao_cy.DensityCalculater([sh], np.eye(2, dtype=np.float32), 2.)
        with self.assertRaises(ValueError):
            sh.value(0., 0., 0., two)
        with self.assertRaises(ValueError):
            sh.add_plane_values(two, two, 0., np.ones(3, dtype=np.float32), two.reshape(1, 2))
        with self.assertRaises(ValueError):
            sh.compute_chi_plane(two, two, 0., np.zeros((1, 2, 2), dtype=np.float32))

    def test_density_tiles_preserve_xyz_and_signs(self):
        from unittest.mock import patch
        _, density = diffuse_fields(ao_cy)
        axes = [np.linspace(-3., 3., n, dtype=np.float32) for n in (5, 4, 7)]
        expected = density.box_values(*axes)
        for capacity in (3, 9, 64):
            with self.subTest(capacity=capacity), patch.object(ao_cy, '_DENSITY_WORKSPACE_BYTES', 2 * 4 * 4 * capacity):
                np.testing.assert_allclose(density.box_values(*axes), expected, atol=1.e-7)

    def test_workspace_allocation_failure_and_retry(self):
        from unittest.mock import patch
        axes = (np.array([-.1, .1], dtype=np.float32),) * 3
        allocate = np.empty
        def fail_scratch(shape, *args, **kwargs):
            if isinstance(shape, tuple) and len(shape) == 2:
                raise MemoryError('Gaussian scratch')
            return allocate(shape, *args, **kwargs)
        for field in diffuse_fields(ao_cy):
            expected = field.box_values(*axes)
            with patch.object(np, 'empty', fail_scratch), self.assertRaisesRegex(MemoryError, 'Gaussian scratch'):
                field.box_values(*axes)
            np.testing.assert_array_equal(field.box_values(*axes), expected)
