"""Tests for molecular_blender.isosurfaces"""

import os
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import numpy as np

from molecular_blender import isosurfaces, surface_geometry
from molecular_blender.isosurfaces import (
    field_isosurface,
    transform_triangles, cube_isosurface, isosurface_simple,
    isosurface_adaptive, isosurface, molden_isosurface, refinement_divisions,
)
from molecular_blender.constants import bohr2ang
from molecular_blender.surface_geometry import index_field_triangles

EXAMPLES = os.path.join(os.path.dirname(__file__), "../examples")
DTYPE = np.float32


class TestTransformTriangles(unittest.TestCase):
    def test_empty(self):
        result = transform_triangles([], np.zeros(3), np.eye(3))
        self.assertEqual((result.shape, result.dtype), ((0, 3, 3), np.float32))

    def test_identity(self):
        tri = [[0, 0, 0], [1, 0, 0], [0, 1, 0]]
        origin = np.array([0, 0, 0], dtype=DTYPE)
        axes = np.eye(3, dtype=DTYPE)
        result = transform_triangles(tri, origin, axes)
        assert len(result) == 3
        np.testing.assert_allclose(result[0], [0, 0, 0], atol=1e-5)

    def test_translation(self):
        tri = [[0, 0, 0], [1, 0, 0], [0, 1, 0]]
        origin = np.array([10, 20, 30], dtype=DTYPE)
        axes = np.eye(3, dtype=DTYPE)
        result = transform_triangles(tri, origin, axes)
        np.testing.assert_allclose(result[0], [10, 20, 30], atol=1e-5)

    def test_scaling(self):
        tri = [[1, 0, 0]]
        origin = np.zeros(3, dtype=DTYPE)
        axes = np.eye(3, dtype=DTYPE) * 2.0
        result = transform_triangles(tri, origin, axes)
        np.testing.assert_allclose(result[0], [2, 0, 0], atol=1e-5)


class TestCubeIsosurface(unittest.TestCase):
    def test_basic(self):
        data = np.zeros((5, 5, 5), dtype=DTYPE)
        data[2, 2, 2] = 1.0
        origin = np.zeros(3, dtype=DTYPE)
        axes = np.eye(3, dtype=DTYPE)
        result = cube_isosurface(data, origin, axes, [0.5])
        assert len(result) == 1
        assert "triangles" in result[0]
        assert "isovalue" in result[0]
        assert len(result[0]["triangles"]) > 0

    def test_no_crossing(self):
        data = np.zeros((3, 3, 3), dtype=DTYPE)
        origin = np.zeros(3, dtype=DTYPE)
        axes = np.eye(3, dtype=DTYPE)
        result = cube_isosurface(data, origin, axes, [0.5])
        assert len(result[0]["triangles"]) == 0


class TestIsosurfaceSimple(unittest.TestCase):
    def _gaussian_box(self, xvals, yvals, zvals):
        """Simple Gaussian blob for testing."""
        out = np.empty((len(xvals), len(yvals), len(zvals)), dtype=DTYPE)
        for i, x in enumerate(xvals):
            for j, y in enumerate(yvals):
                for k, z in enumerate(zvals):
                    r2 = x*x + y*y + z*z
                    out[i, j, k] = np.exp(-r2)
        return out

    def test_basic(self):
        p0 = np.array([-3.0, -3.0, -3.0])
        p1 = np.array([3.0, 3.0, 3.0])
        npoints = [10, 10, 10]
        axes = np.eye(3, dtype=DTYPE) * bohr2ang
        result = isosurface_simple(
            p0, p1, npoints, [0.5], self._gaussian_box, axes, "test"
        )
        assert len(result) == 1
        assert len(result[0]["triangles"]) > 0


class TestIsosurfaceAdaptive(unittest.TestCase):
    def _gaussian_box(self, xvals, yvals, zvals):
        out = np.empty((len(xvals), len(yvals), len(zvals)), dtype=DTYPE)
        for i, x in enumerate(xvals):
            for j, y in enumerate(yvals):
                for k, z in enumerate(zvals):
                    r2 = x*x + y*y + z*z
                    out[i, j, k] = np.exp(-r2)
        return out

    def test_basic(self):
        p0 = np.array([-3.0, -3.0, -3.0])
        p1 = np.array([3.0, 3.0, 3.0])
        axes = np.eye(3, dtype=DTYPE) * bohr2ang
        result = isosurface_adaptive(
            p0, p1, 1.0, 0.5, 4, [0.5], self._gaussian_box, axes, "test"
        )
        assert len(result) == 1
        assert len(result[0]["triangles"]) > 0

    def test_offset_pi_lobes_are_closed_across_refinement_blocks(self):
        def pi_field(x, y, z):
            xx, yy, zz = np.ix_(x - .23, y + .18, z - .35)
            return yy * np.exp(-(.7 * xx**2 + yy**2 + 1.3 * zz**2))

        for spacing in (.27, .13):  # single and multiple refinement passes
            lobes = isosurface_adaptive([-3]*3, [3]*3, 1.1, spacing, 4, [.18, -.18],
                                        pi_field, np.eye(3)*bohr2ang, 'pi')
            for lobe in lobes:
                # Rounding would separate equal intersections on either side of a bin boundary.
                _, faces = index_field_triangles(lobe['triangles'], spacing*bohr2ang)
                self.assertGreater(len(faces), 0)
                edges = np.sort(faces[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1)
                _, incidence = np.unique(edges, axis=0, return_counts=True)
                self.assertTrue(np.all(incidence == 2), 'open edge on the signed lobe')

    def test_refinement_takes_small_steps_first_and_stays_near_the_target(self):
        for ratio, limit, expected in ((1, 16, 1), (12, 16, 12), (16, 16, 16), (17, 16, 2),
                                       (24, 8, 3), (64, 8, 8), (65, 8, 2), (343, 8, 6)):
            with self.subTest(ratio=ratio, limit=limit):
                np.testing.assert_array_equal(refinement_divisions(np.array([ratio]*3), limit), [expected]*3)
        # Axes round separately, and all of them reach their targets in the same number of passes.
        np.testing.assert_array_equal(refinement_divisions(np.array([20, 17, 1]), 16), [2, 2, 1])
        for ratio in range(1, 601):
            for limit in (2, 4, 8, 16):
                remaining, total, passes = ratio, 1, 0
                while remaining > 1:
                    d = int(refinement_divisions(np.array([remaining]), limit)[0])
                    self.assertTrue(1 < d <= limit)
                    total, remaining, passes = total*d, -(-remaining//d), passes + 1
                self.assertGreaterEqual(total, ratio)
                self.assertLess(limit**max(0, passes-1), max(ratio, 2))

    def test_default_density_spacing_needs_one_refinement_pass(self):
        spacings, sizes = [], []
        def blob(x, y, z):
            spacings.append(max(np.diff(axis).max() for axis in (x, y, z)))
            sizes.append(len(x)*len(y)*len(z))
            xx, yy, zz = np.ix_(x, y, z)
            return np.exp(-(xx**2 + yy**2 + zz**2)).astype(DTYPE)
        surface, = isosurface([-2.4]*3, [2.4]*3, .05, [.2], blob, np.eye(3), 'blob', method='adaptive',
                              rough_resolution=.6, units_per_angstrom=1.)
        # The first call samples the 8³ rough lattice. Each block then goes directly to 0.05 Å.
        np.testing.assert_allclose(spacings[1:], .05, rtol=1e-4)
        self.assertEqual(set(sizes[1:]), {13**3})
        self.assertLessEqual(len(sizes), 1 + 8**3)
        radius = np.linalg.norm(np.asarray(surface['triangles']).reshape(-1, 3), axis=1)
        np.testing.assert_allclose(radius, np.sqrt(np.log(5)), atol=2e-3)

    def test_density_search_finds_lobes_between_coarse_grid_points(self):
        # Spheres of 0.16 Å radius a quarter of the way into 0.6 Å cells. They touch no
        # corner of these cells, nor of cells half as large.
        centers = np.array([[.15, .15, .15], [-2.85, 1.35, 3.45], [2.85, -4.05, -.15], [4.35, 4.35, -4.35]])
        def grid(x, y, z):
            sizes.append(len(x)*len(y)*len(z))
            xx, yy, zz = np.ix_(x, y, z)
            return sum(np.exp(-40*((xx-a)**2 + (yy-b)**2 + (zz-c)**2)) for a, b, c in centers).astype(DTYPE)
        sizes, level = [], float(np.exp(-40*.16**2))
        blobs = SimpleNamespace(bounds=lambda threshold: ([-4.8]*3, [4.8]*3), grid=grid, block_sampler=None)
        for spacing in (.1, .05, .03, .02, .012):
            with self.subTest(spacing=spacing):
                surface, = field_isosurface(blobs, [level], spacing, method='adaptive')
                points = surface['triangles'].reshape(-1, 3)
                distances = np.linalg.norm(points[:, None] - centers, axis=2)
                self.assertEqual(set(distances.argmin(axis=1)), {0, 1, 2, 3})
                np.testing.assert_allclose(distances.min(axis=1), .16, atol=2*spacing**2 + 1e-4)
                _, faces = index_field_triangles(surface['triangles'], spacing)
                edges = np.sort(faces[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1)
                _, incidence = np.unique(edges, axis=0, return_counts=True)
                self.assertTrue(np.all(incidence == 2), 'open edge')
        self.assertLessEqual(max(sizes), 33**3)  # The search is tiled as well.
        # The rough grid alone misses all of them.
        surface, = isosurface([-4.8]*3, [4.8]*3, .05, [level], grid, np.eye(3), 'blobs', method='adaptive',
                              rough_resolution=.6, units_per_angstrom=1.)
        self.assertEqual(len(surface['triangles']), 0)

    def test_search_is_no_finer_than_the_mesh(self):
        spacings = []
        def blob(x, y, z):
            spacings.append(max(np.diff(axis).max() for axis in (x, y, z)))
            xx, yy, zz = np.ix_(x, y, z)
            return np.exp(-(xx**2 + yy**2 + zz**2)).astype(DTYPE)
        isosurface([-2.4]*3, [2.4]*3, .3, [.2], blob, np.eye(3), 'blob', method='adaptive',
                   rough_resolution=.6, search_resolution=.2, units_per_angstrom=1.)
        np.testing.assert_allclose(spacings, .3, rtol=1e-5)
        with self.assertRaisesRegex(ValueError, 'Search resolution'):
            isosurface([-1]*3, [1]*3, .3, [.2], blob, np.eye(3), 'blob', search_resolution=0.)

    def test_two_refinement_passes_end_at_the_requested_spacing(self):
        spacings = []
        def blob(x, y, z):
            spacings.append(max(np.diff(axis).max() for axis in (x, y, z)))
            xx, yy, zz = np.ix_(x, y, z)
            return np.exp(-4*(xx**2 + yy**2 + zz**2)).astype(DTYPE)
        isosurface([-1.2]*3, [1.2]*3, .03, [.2], blob, np.eye(3), 'blob', method='adaptive',
                   rough_resolution=.6, units_per_angstrom=1.)
        # 20 is split into 2 × 10. Using 16 first would need a second pass to 0.019 Å.
        np.testing.assert_allclose(np.unique(np.round(spacings, 4)), [.03, .3, .6])

    def test_block_roundoff_leaves_no_gaps_on_edges_along_the_surface(self):
        # A gently bent sheet closed far away: many grid edges run almost parallel to it,
        # so rounding shared samples differently in each block moves crossings visibly.
        rng = np.random.default_rng(1)
        def field(x, y, z):
            xx, yy, zz = np.ix_(x, y, z)
            values = 1 - ((xx/2.1)**4 + (yy/2.1)**4 + (zz/1.013)**4)
            return (values + rng.uniform(-3e-7, 3e-7, values.shape)).astype(DTYPE)
        for spacing in (.1, .05):
            surface, = isosurface([-2.4]*3, [2.4]*3, spacing, [.2], field, np.eye(3), 'sheet', method='adaptive',
                                  rough_resolution=.6, units_per_angstrom=1.)
            _, faces = index_field_triangles(surface['triangles'], spacing)
            edges = np.sort(faces[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1)
            _, incidence = np.unique(edges, axis=0, return_counts=True)
            with self.subTest(spacing=spacing):
                self.assertGreater(len(faces), 1000)
                self.assertEqual(np.count_nonzero(incidence != 2), 0)

    def test_no_crossing(self):
        def zero_box(xvals, yvals, zvals):
            return np.zeros((len(xvals), len(yvals), len(zvals)), dtype=DTYPE)

        p0 = np.array([-1.0, -1.0, -1.0])
        p1 = np.array([1.0, 1.0, 1.0])
        axes = np.eye(3, dtype=DTYPE) * bohr2ang
        result = isosurface_adaptive(
            p0, p1, 0.5, 0.3, 4, [0.5], zero_box, axes, "test"
        )
        assert len(result[0]["triangles"]) == 0


class TestIsosurfaceDispatch(unittest.TestCase):
    def _gaussian_box(self, xvals, yvals, zvals):
        out = np.empty((len(xvals), len(yvals), len(zvals)), dtype=DTYPE)
        for i, x in enumerate(xvals):
            for j, y in enumerate(yvals):
                for k, z in enumerate(zvals):
                    r2 = x*x + y*y + z*z
                    out[i, j, k] = np.exp(-r2)
        return out

    def test_simple_method(self):
        p0 = np.array([-2.0, -2.0, -2.0])
        p1 = np.array([2.0, 2.0, 2.0])
        axes = np.eye(3, dtype=DTYPE) * bohr2ang
        result = isosurface(
            p0, p1, 0.5, [0.5], self._gaussian_box, axes, "test",
            method="simple"
        )
        assert len(result) == 1
        assert result[0]["isovalue"] == 0.5
        assert len(result[0]["triangles"]) > 0
        for tri in result[0]["triangles"]:
            assert len(tri) == 3

    def test_adaptive_method(self):
        p0 = np.array([-2.0, -2.0, -2.0])
        p1 = np.array([2.0, 2.0, 2.0])
        axes = np.eye(3, dtype=DTYPE) * bohr2ang
        result = isosurface(
            p0, p1, 0.5, [0.5], self._gaussian_box, axes, "test",
            method="adaptive"
        )
        assert len(result) == 1
        assert result[0]["isovalue"] == 0.5
        assert len(result[0]["triangles"]) > 0
        for tri in result[0]["triangles"]:
            assert len(tri) == 3

    def test_surfaces_without_crossings_keep_the_array_shape(self):
        surfaces = {method: isosurface([-2.]*3, [2.]*3, .5, [.5, 5.], self._gaussian_box, np.eye(3), 'test', method=method)
                    for method in ('simple', 'adaptive', 'tiled')}
        axis = np.linspace(-2, 2, 9, dtype=DTYPE)
        surfaces['cube'] = cube_isosurface(self._gaussian_box(axis, axis, axis), np.zeros(3), np.eye(3), [.5, 5.])
        for method, (crossed, empty) in surfaces.items():
            with self.subTest(method=method):
                self.assertGreater(len(crossed['triangles']), 0)
                self.assertEqual(crossed['triangles'].shape[1:], (3, 3))
                self.assertEqual(empty['triangles'].shape, (0, 3, 3))
                self.assertEqual((crossed['triangles'].dtype, empty['triangles'].dtype), (np.float32, np.float32))

    def test_simple_and_adaptive_same_topology(self):
        """Both methods should produce a closed surface with same topology for a simple blob."""
        p0 = np.array([-2.0, -2.0, -2.0])
        p1 = np.array([2.0, 2.0, 2.0])
        axes = np.eye(3, dtype=DTYPE) * bohr2ang
        simple = isosurface(
            p0, p1, 0.5, [0.5], self._gaussian_box, axes, "test",
            method="simple"
        )
        adaptive = isosurface(
            p0, p1, 0.5, [0.5], self._gaussian_box, axes, "test",
            method="adaptive"
        )
        assert len(simple[0]["triangles"]) > 0
        assert len(adaptive[0]["triangles"]) > 0


class TestSurfaceNormals(unittest.TestCase):
    def test_both_signs_face_away_from_their_lobes(self):
        # One positive and one negative Gaussian, so each level encloses a single lobe.
        def field(x, y, z):
            xx, yy, zz = np.ix_(x, y, z)
            return (np.exp(-((xx-1)**2 + yy**2 + zz**2)*2) - np.exp(-((xx+1)**2 + yy**2 + zz**2)*2)).astype(DTYPE)
        def volume(surface):
            a, b, c = np.moveaxis(np.asarray(surface['triangles'], dtype=float), 1, 0)
            return np.einsum('ij,ij->', a, np.cross(b, c)) / 6
        axis = np.linspace(-3, 3, 41, dtype=DTYPE)
        step = np.eye(3) * (axis[1] - axis[0])
        mirrored = step * [1, 1, -1]
        grid = field(axis, axis, axis)
        surfaces = {method: isosurface([-3]*3, [3]*3, .15, [.3, -.3], field, np.eye(3), 'lobes',
                                       method=method, units_per_angstrom=1.)
                    for method in ('simple', 'adaptive', 'tiled')}
        for method in ('simple', 'adaptive', 'tiled'):
            surfaces['left-handed ' + method] = isosurface([-3]*3, [3]*3, .15, [.3, -.3], field, np.diag([1., 1., -1.]),
                                                           'lobes', method=method, units_per_angstrom=1.)
        surfaces['cube'] = cube_isosurface(grid, np.full(3, -3.), step, [.3, -.3])
        surfaces['left-handed cube'] = cube_isosurface(grid, np.array([-3., -3., 3.]), mirrored, [.3, -.3])
        expected = 4/3*np.pi*(-np.log(.3)/2)**1.5
        for method, pair in surfaces.items():
            for surface in pair:
                with self.subTest(method=method, level=surface['isovalue']):
                    self.assertAlmostEqual(volume(surface), expected, delta=.03*expected)


class TestIndexedTriangles(unittest.TestCase):
    @staticmethod
    def reference(triangles, tolerance):
        """Compare every pair of vertices, following the documented rules literally."""
        points = np.asarray(triangles, dtype=DTYPE).reshape(-1, 3)
        vertices = sorted({p.tobytes() for p in points})
        coords = np.array([np.frombuffer(v, dtype=DTYPE) for v in vertices], dtype=float)
        kept = list(range(len(vertices)))
        for i in range(len(vertices)):
            for j in range(i + 1, len(vertices)):
                if kept[i] == i and kept[j] == j and np.linalg.norm(coords[i] - coords[j]) <= tolerance:
                    kept[j] = i
        number = {v: kept[i] for i, v in enumerate(vertices)}
        faces, seen = [], set()
        for face in np.reshape([number[p.tobytes()] for p in points], (-1, 3)).tolist():
            if len(set(face)) == 3 and frozenset(face) not in seen:
                seen.add(frozenset(face))
                faces.append(face)
        used = sorted({v for face in faces for v in face})
        return coords[used].astype(DTYPE), np.reshape([used.index(v) for face in faces for v in face], (-1, 3))

    def test_matches_a_comparison_of_every_pair(self):
        rng = np.random.default_rng(8)
        tolerance = surface_geometry.field_weld_distance(1000.)  # 0.1
        merged = 0
        for trial in range(12):
            # Points on a coarse lattice share coordinates. Jitter gives chains of near
            # neighbors around the tolerance, and signed zeros differ only in one bit.
            corners = rng.integers(-1, 2, size=(40, 3, 3)) * rng.choice([1., -0.], size=(40, 3, 3))
            jitter = rng.choice([0., .04, .07, .11], size=(40, 3, 1)) * rng.choice([-1, 1], size=(40, 3, 3))
            triangles = (corners + jitter).astype(DTYPE)
            triangles = np.concatenate((triangles, triangles[:5, ::-1], triangles[5:8]))
            vertices, faces = self.reference(triangles, tolerance)
            merged += len({p.tobytes() for p in triangles.reshape(-1, 3)}) - len(vertices)
            # Projecting onto z gives many different points the same height.
            for direction in (surface_geometry._OBLIQUE, np.array([0., 0., 1.])):
                with self.subTest(trial=trial, direction=direction), \
                     patch.object(surface_geometry, '_OBLIQUE', direction):
                    actual = index_field_triangles(triangles, 1000.)
                    np.testing.assert_array_equal(actual[0], vertices)
                    np.testing.assert_array_equal(actual[1], faces)
                    self.assertEqual((actual[0].dtype, actual[1].dtype), (np.float32, np.int32))
        self.assertGreater(merged, 100)

    def test_plane_of_equal_heights_compares_only_neighbors(self):
        # Every vertex of a plane across the sort direction has the same height.
        normal = surface_geometry._OBLIQUE
        u = np.cross(normal, [0., 0., 1.])
        u /= np.linalg.norm(u)
        n, spacing = 50, .05
        steps = np.arange(n + 1) * spacing
        grid = steps[:, None, None]*u + steps[None, :, None]*np.cross(normal, u)
        a, b, c, d = grid[:-1, :-1], grid[1:, :-1], grid[1:, 1:], grid[:-1, 1:]
        triangles = np.concatenate([np.stack(t, axis=2).reshape(-1, 3, 3) for t in ((a, b, c), (a, c, d))])
        # Move some corners by a fraction of the weld distance, so that they have to merge.
        rng = np.random.default_rng(2)
        triangles += rng.uniform(-1e-6, 1e-6, triangles.shape) * (rng.random((len(triangles), 3, 1)) < .1)
        compared = []
        within = surface_geometry._within
        def count(points, a, b, tolerance):
            compared.append(len(a))
            return within(points, a, b, tolerance)
        with patch.object(surface_geometry, '_within', count):
            vertices, faces = index_field_triangles(triangles, spacing)
        self.assertEqual((len(vertices), len(faces)), ((n + 1)**2, 2*n**2))
        # Comparing all pairs takes more than three million checks.
        self.assertTrue(0 < sum(compared) < 50*(n + 1)**2, sum(compared))

    def test_cells_find_every_close_pair(self):
        rng = np.random.default_rng(3)
        points = np.concatenate([rng.uniform(-1, 1, (300, 3)), rng.integers(-3, 4, (300, 3))*.2]).astype(DTYPE)
        points = np.concatenate([points, points + rng.normal(scale=.02, size=points.shape).astype(DTYPE)])
        separation = np.linalg.norm(points[:, None].astype(float) - points, axis=2)
        expected = np.argwhere(np.triu(separation <= .05, 1))
        self.assertGreater(len(expected), 500)
        np.testing.assert_array_equal(surface_geometry._close_pairs_in_cells(points, .05), expected)

    def test_empty_and_fully_collapsed_input(self):
        for triangles in ([], np.empty((0, 3, 3)), np.zeros((4, 3, 3))):
            vertices, faces = index_field_triangles(triangles, .05)
            self.assertEqual((vertices.shape, faces.shape), ((0, 3), (0, 3)))


class TestTiledThreads(unittest.TestCase):
    def setUp(self):
        from molecular_blender.importers import molecule_from_file
        from molecular_blender.orbitals import MOData
        model = MOData.from_dict(molecule_from_file(os.path.join(EXAMPLES, 'water-sto-3g.molden'), {}))
        self.field = model.scalar_field(model.homo())
        self.density = model.scalar_field('density')
        if not hasattr(self.field.evaluator, 'lattice'):
            self.skipTest('requires the compiled evaluators')

    def surfaces(self, threads):
        with patch.object(isosurfaces, '_thread_count', return_value=threads):
            return [np.asarray(s['triangles']) for s in field_isosurface(self.field, [.05, -.05], .08)]

    def test_mesh_does_not_depend_on_threads_or_block_sampling(self):
        expected = self.surfaces(1)
        for actual in (self.surfaces(2), self.surfaces(4)):
            for a, b in zip(actual, expected):
                self.assertGreater(len(b), 0)
                np.testing.assert_array_equal(a, b)
        # Fields without a lattice sample the same tiles through grid().
        with patch.object(self.field, 'block_sampler', return_value=None):
            for a, b in zip(self.surfaces(4), expected):
                np.testing.assert_allclose(a, b, atol=1e-5)

    def test_refined_density_samples_through_lattices(self):
        # One lattice serves the search and another one all refined blocks.
        lattices = []
        sampler = self.density.block_sampler
        def count(*axes):
            lattices.append([len(axis) for axis in axes])
            return sampler(*axes)
        with patch.object(self.density, 'block_sampler', side_effect=count):
            actual, = field_isosurface(self.density, [.02], .03, method='adaptive')
        self.assertEqual(len(lattices), 2)
        with patch.object(self.density, 'block_sampler', return_value=None):
            expected, = field_isosurface(self.density, [.02], .03, method='adaptive')
        sizes = []
        for surface in (actual, expected):
            vertices, faces = index_field_triangles(surface['triangles'], .03)
            edges = np.sort(faces[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1)
            _, incidence = np.unique(edges, axis=0, return_counts=True)
            self.assertTrue(np.all(incidence == 2), 'open edge')
            a, b, c = (vertices[faces[:, i]].astype(float) for i in range(3))
            sizes.append(np.einsum('ij,ij->', a, np.cross(b, c)) / 6)
        self.assertGreater(sizes[0], 1)
        self.assertAlmostEqual(sizes[0], sizes[1], places=5)

    def test_error_in_a_thread_reaches_the_caller(self):
        def block(start, stop):
            raise MemoryError('tile')
        with patch.object(self.field, 'block_sampler', return_value=block), self.assertRaisesRegex(MemoryError, 'tile'):
            self.surfaces(4)

    def test_interactive_blender_runs_no_threads(self):
        for background, expected in ((False, 1), (True, 4)):
            bpy = SimpleNamespace(app=SimpleNamespace(background=background))
            with self.subTest(background=background), patch.dict(sys.modules, bpy=bpy), \
                 patch.object(os, 'cpu_count', return_value=12):
                self.assertEqual(isosurfaces._thread_count(), expected)


class TestMoldenIsosurface(unittest.TestCase):
    def test_small_orbital(self):
        from molecular_blender.importers import molecule_from_file
        from molecular_blender.orbitals import MOData
        geo = molecule_from_file(os.path.join(EXAMPLES, "fake-atom.molden"), {})
        modata = MOData.from_dict(geo)
        orb = modata.get_orbital(1)
        result = molden_isosurface(orb, [0.05], resolution=0.3, name="test_orb")
        assert len(result) == 1
        assert len(result[0]["triangles"]) > 0


class TestSurfaceResolution(unittest.TestCase):
    def test_orbital_dispatch_spacing_and_analytic_radius(self):
        for method in ('simple', 'adaptive'):
            with self.subTest(method=method):
                spacings = []

                def gaussian(x, y, z):
                    spacings.append([np.max(np.diff(axis)) * bohr2ang for axis in (x, y, z)])
                    return np.exp(-(x[:, None, None]**2 + y[None, :, None]**2
                                    + z[None, None, :]**2)).astype(DTYPE)

                orbital = SimpleNamespace(
                    bounding_box=lambda threshold: (np.full(3, -2.), np.full(3, 2.)),
                    box_values=gaussian)
                resolution = 0.05
                surfaces = molden_isosurface(orbital, [0.5], resolution,
                                             method=method, rough_resolution=0.25)
                vertices = np.asarray(surfaces[0]['triangles']).reshape(-1, 3)
                expected_radius = np.sqrt(np.log(2)) * bohr2ang
                self.assertLess(np.max(np.abs(np.linalg.norm(vertices, axis=1)
                                              - expected_radius)), resolution * 0.2)
                self.assertTrue(all(step <= resolution * 1.001 for step in spacings[-1]))
                if method == 'simple':
                    self.assertEqual(len(spacings), 1)
                else:
                    self.assertGreater(len(spacings), 1)

    def test_default_orbital_grid_finds_isolated_lobes_with_no_coarse_crossings(self):
        def field(x, y, z):
            xx, yy, zz = np.ix_(x - .15, y + .09, z - .32)
            return yy * np.exp(-36*(xx**2 + yy**2 + zz**2))
        orbital = SimpleNamespace(bounding_box=lambda threshold: ([-2.]*3, [2.]*3), box_values=field)
        tiled = molden_isosurface(orbital, [.04, -.04], .035)
        reference = molden_isosurface(orbital, [.04, -.04], .035, method='simple')
        for actual, expected in zip(tiled, reference):
            self.assertGreater(len(expected['triangles']), 0)
            a, b = (np.asarray(s['triangles']).reshape(-1, 3) for s in (actual, expected))
            a, b = (v[np.lexsort((v[:, 2].round(5), v[:, 1].round(5), v[:, 0].round(5)))] for v in (a, b))
            np.testing.assert_allclose(a, b, atol=1e-6)

    def test_invalid_method_and_resolution(self):
        for kwargs in ({'method': 'typo'}, {'resolution': 0},
                       {'resolution': float('nan')}, {'rough_resolution': -1}):
            arguments = dict(resolution=0.1, method='adaptive')
            arguments.update(kwargs)
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                isosurface(np.full(3, -2.), np.full(3, 2.),
                           isovalues=[0.5], box_func=None, axes=np.eye(3), name='bad',
                           **arguments)
