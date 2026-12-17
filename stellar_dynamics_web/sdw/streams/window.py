"""Sky-only geometry for a target-centred 10° square, using the audited tracks."""
from functools import lru_cache

import numpy as np

from .catalogue import load_catalogue, load_nodes
from .geometry import nearest_point, separation, unit_vectors


HALF_WIDTH_DEG = 5.0
_HALF = np.tan(np.deg2rad(HALF_WIDTH_DEG))
TAN_LIMIT = np.rad2deg(_HALF)
# Angular distance from the centre to a corner, for the catalogue cap prefilter.
_CORNER_RADIUS = np.rad2deg(np.arctan(np.sqrt(2.0) * _HALF))


def tangent_basis(ra, dec):
    centre = unit_vectors(ra, dec)
    east = unit_vectors(ra + 90., 0.)
    return np.column_stack((east, np.cross(centre, east), centre))


def _project(local):
    """Gnomonic east/north coordinates in tangent-plane degrees."""
    return np.rad2deg(local[..., :2] / local[..., 2, None])


def _visible_paths(local, valid, breaks):
    """Clip minor great-circle arcs to the four sides before projecting.

    The direction of a chord between two unit vectors follows their minor arc.
    Each field boundary is a plane through the observer, so its intersection
    with a chord is linear, including when both nodes are outside the field.
    """
    east, north, forward = local.T
    half = _HALF * forward
    sides = np.column_stack((half + east, half - east, half + north, half - north))
    sides[np.abs(sides) < 1e-14] = 0.  # Include nodes on the closed square despite roundoff.
    valid = valid & np.isfinite(local).all(axis=1)
    inside = valid & (sides >= 0).all(axis=1)
    edges = valid[:-1] & valid[1:] & ~breaks[1:]
    edges &= ((sides[:-1] >= 0) | (sides[1:] >= 0)).all(axis=1)
    # Antipodal endpoints do not define a unique minor arc.
    edges &= np.linalg.norm(local[:-1] + local[1:], axis=1) > 1e-10
    ids = np.flatnonzero(edges)
    a, b = sides[ids], sides[ids + 1]
    cross = np.divide(a, a - b, out=np.zeros_like(a), where=a != b)
    enter = np.where(a < 0, cross, 0.).max(axis=1)
    leave = np.where(b < 0, cross, 1.).min(axis=1)
    hit = enter <= leave
    ids, enter, leave = ids[hit], enter[hit], leave[hit]

    paths = []
    if len(ids):
        start = local[ids]
        delta = local[ids + 1] - start
        first = _project(start + enter[:, None] * delta)
        last = _project(start + leave[:, None] * delta)
        cut = (np.diff(ids) != 1) | (leave[:-1] < 1.) | (enter[1:] > 0.)
        bounds = np.r_[0, np.flatnonzero(cut) + 1, len(ids)]
        for i, j in zip(bounds[:-1], bounds[1:]):
            paths.append(np.vstack((first[i], last[i:j])))
        inside[ids] = False
        inside[ids + 1] = False
    paths.extend(point[None, :] for point in _project(local[inside]))
    return paths


@lru_cache(maxsize=4)
def window_tracks(ra, dec):
    """Return only visible paths and their full-track spherical closest points."""
    basis = tangent_basis(ra, dec)
    centre = basis[:, 2]
    visible = []
    for track in load_catalogue()['tracks']:
        cap_offset = np.rad2deg(separation(centre, track['cap_center']))
        if cap_offset > track['cap_radius_deg'] + _CORNER_RADIUS + 1e-9:
            continue
        nodes = load_nodes(track['nodes_file'])
        local = unit_vectors(nodes['ra'], nodes['dec']) @ basis
        paths = _visible_paths(local, nodes['valid_sky'], nodes['break_before'])
        if paths:
            point = nearest_point(ra, dec, nodes)
            near_xy = _project(unit_vectors(point['ra'], point['dec']) @ basis)
            visible.append(dict(track_id=track['track_id'], stream_id=track['stream_id'],
                                default_on=track['default_on'], paths=paths,
                                nearest=point, nearest_xy=near_xy))
    return sorted(visible, key=lambda t: (t['nearest']['angular_offset_deg'], t['track_id']))
