import math
import pytest
from polygon_routing.geometry import (
    dist, cross, segments_properly_intersect,
    ray_segment_intersect_y, point_inside_polygon,
)


def test_dist():
    assert math.isclose(dist((0, 0), (3, 4)), 5.0)
    assert dist((1, 1), (1, 1)) == 0.0


def test_cross_ccw():
    assert cross((0, 0), (1, 0), (0, 1)) > 0


def test_cross_cw():
    assert cross((0, 0), (0, 1), (1, 0)) < 0


def test_cross_collinear():
    assert abs(cross((0, 0), (1, 0), (2, 0))) < 1e-9


def test_segments_intersect_simple():
    assert segments_properly_intersect((0, 0), (2, 2), (0, 2), (2, 0))


def test_segments_no_intersect_parallel():
    assert not segments_properly_intersect((0, 0), (1, 0), (0, 1), (1, 1))


def test_segments_no_intersect_touching_endpoint():
    # Endpoints touching is NOT a proper intersection
    assert not segments_properly_intersect((0, 0), (1, 0), (1, 0), (2, 0))


def test_ray_hits_segment():
    y = ray_segment_intersect_y(0.5, 0.0, (0.0, 1.0), (1.0, 1.0))
    assert y is not None
    assert math.isclose(y, 1.0)


def test_ray_misses_segment():
    y = ray_segment_intersect_y(2.0, 0.0, (0.0, 1.0), (1.0, 1.0))
    assert y is None


def test_ray_below_start():
    # Intersection exists but is below ray_y0
    y = ray_segment_intersect_y(0.5, 2.0, (0.0, 1.0), (1.0, 1.0))
    assert y is None


def test_point_inside_square():
    sq = [(0, 0), (4, 0), (4, 4), (0, 4)]
    assert point_inside_polygon((2, 2), sq)
    assert not point_inside_polygon((5, 2), sq)
    assert not point_inside_polygon((-1, 2), sq)


def test_point_inside_l_shape():
    l = [(0,0),(6,0),(6,3),(3,3),(3,6),(0,6)]
    assert point_inside_polygon((1, 1), l)
    assert not point_inside_polygon((5, 5), l)
