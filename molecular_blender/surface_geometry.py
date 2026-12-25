# Copyright (C) 2014-2025 Shane Parker, Joshua Szekely
# SPDX-License-Identifier: GPL-3.0-or-later

"""Index marching-cubes triangles in source-space angstroms."""
from itertools import product

import numpy as np

# A unit vector whose components have no integer relation, so that different grid
# points do not project onto the same height.
_OBLIQUE = 2. ** (np.arange(3) / 3)
_OBLIQUE /= np.linalg.norm(_OBLIQUE)


def field_weld_distance(resolution):
    # Intersections are shared to float32 precision. A fixed 0.01 Å weld
    # also merges distinct vertices on fine grids and can tear a closed mesh.
    return resolution * 1e-4


def _distinct_points(points):
    """Return the rows of each distinct point sorted by height, their heights, and the index of
    every point among them.

    Equal points have equal heights, and close points have close heights, so one sort
    finds both. In the unlikely case that a different point shares a height, a distinct
    point may be listed twice; it then merges with itself at zero distance.
    """
    x, y, z = points.T.astype(float)
    height = x * _OBLIQUE[0] + y * _OBLIQUE[1] + z * _OBLIQUE[2]
    order = np.argsort(height)
    bits = points.view(np.int32)[order]
    first = np.ones(len(points), dtype=bool)
    np.any(bits[1:] != bits[:-1], axis=1, out=first[1:])
    index = np.empty(len(points), dtype=np.int32)
    index[order] = np.cumsum(first) - 1
    rows = order[first]
    return rows, height[rows], index


def _close_pairs(points, heights, tolerance):
    """Pairs of rows within the tolerance, for points sorted by height."""
    pairs, candidates = [], 0
    # A separation cannot be shorter than its height difference. The margin covers roundoff.
    for offset in range(1, len(points)):
        row = np.flatnonzero(heights[offset:] - heights[:-offset] <= tolerance * 1.001)
        if not len(row):
            break
        candidates += len(row)
        if candidates > 4 * len(points):
            return _close_pairs_in_cells(points, tolerance)
        pairs.append(_within(points, row, row + offset, tolerance))
    return np.concatenate(pairs) if pairs else np.empty((0, 2), dtype=np.intp)


def _close_pairs_in_cells(points, tolerance):
    """Find the same pairs when many points share a height, as on a plane across _OBLIQUE."""
    size = 4 * tolerance
    pairs = [np.empty((0, 2), dtype=np.intp)]
    # Cell walls can separate a close pair. Shifting them by half a cell along an axis
    # joins it again, so one of these eight grids holds both points in one cell.
    for shift in product((0., .5), repeat=3):
        cells = np.floor(points / size + shift).astype(np.int64).astype(np.uint64)
        # Overflow is intended: a shared key only selects pairs for the distance check.
        keys = ((cells[:, 0] * np.uint64(0x9E3779B97F4A7C15) + cells[:, 1]) * np.uint64(0xC2B2AE3D27D4EB4F)
                + cells[:, 2]) * np.uint64(0x165667B19E3779F9)
        order = np.argsort(keys)
        keys = keys[order]
        for offset in range(1, len(points)):
            row = np.flatnonzero(keys[offset:] == keys[:-offset])
            if not len(row):
                break
            pairs.append(_within(points, order[row], order[row + offset], tolerance))
    return np.unique(np.sort(np.concatenate(pairs), axis=1), axis=0)


def _within(points, a, b, tolerance):
    """Keep the pairs of rows whose points lie within the tolerance."""
    separation = points[a].astype(float) - points[b]
    close = np.sum(separation**2, axis=1) <= tolerance**2
    return np.column_stack((a[close], b[close]))


def _without_coincident_faces(faces):
    """Keep the first of the faces that share all three corners."""
    corners = np.sort(faces, axis=1).astype(np.uint64)
    # Overflow is intended: a repeated hash only selects faces for the exact comparison.
    keys = (corners[:, 0] * np.uint64(0x9E3779B97F4A7C15) + corners[:, 1]) * np.uint64(0xC2B2AE3D27D4EB4F) + corners[:, 2]
    ordered = np.sort(keys)
    repeated = ordered[1:][ordered[1:] == ordered[:-1]]
    if not len(repeated):
        return faces
    candidates = np.flatnonzero(np.isin(keys, repeated))
    _, first = np.unique(corners[candidates], axis=0, return_index=True)
    keep = np.ones(len(faces), dtype=bool)
    keep[candidates] = False
    keep[candidates[first]] = True
    return faces[keep]


def index_field_triangles(triangles, resolution):
    """Share float32 intersections and close sub-grid seams before allocating a Blender mesh."""
    points = np.ascontiguousarray(triangles, dtype=np.float32).reshape(-1, 3)
    if not len(points):
        return points, np.empty((0, 3), dtype=np.int32)
    rows, heights, index = _distinct_points(points)
    by_height = points[rows]
    # Number the vertices by their bytes, independently of the order of the triangles.
    order = np.argsort(by_height.view(np.dtype((np.void, by_height.strides[0]))).ravel())
    number = np.empty(len(order), dtype=np.int32)
    number[order] = np.arange(len(order), dtype=np.int32)
    vertices = by_height[order]

    # Adjacent marching cells can interpolate the same edge in opposite directions.
    # Merge residual roundoff by distance: each vertex joins the first one in reach
    # that has not itself been merged.
    representatives = np.arange(len(vertices), dtype=np.int32)
    pairs = np.sort(number[_close_pairs(by_height, heights, field_weld_distance(resolution))], axis=1)
    for kept, other in pairs[np.lexsort((pairs[:, 1], pairs[:, 0]))].tolist():
        if representatives[kept] == kept and representatives[other] == other:
            representatives[other] = kept

    faces = representatives[number[index]].reshape(-1, 3)
    a, b, c = faces.T
    faces = faces[(a != b) & (b != c) & (c != a)]
    # Collapsing a tiny sliver can also make two faces share all three corners.
    faces = _without_coincident_faces(faces)
    used = np.zeros(len(vertices), dtype=bool)
    used[faces] = True
    return vertices[used], (np.cumsum(used, dtype=np.int32) - 1)[faces]


def field_geometry(definition, resolution):
    if 'faces' in definition:
        return definition['vertices'], definition['faces']
    return index_field_triangles(definition['triangles'], resolution)
