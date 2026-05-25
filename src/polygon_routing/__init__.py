"""
polygon-routing
===============
Divide-and-conquer preprocessing for approximate shortest-path routing
in simple polygons.

Reference
---------
Gaur & Inkulu, "A divide-and-conquer based preprocessing for routing in a
simple polygon", JOCO 2025.  https://doi.org/10.1007/s10878-025-01345-9
"""

from polygon_routing.polygon import SimplePolygon
from polygon_routing.preprocessor import RoutingPreprocessor
from polygon_routing.router import Router


def build_routing_scheme(
    vertices,
    epsilon: float = 0.5,
):
    """
    Preprocess *vertices* (CCW simple polygon) and return a ready router.

    Parameters
    ----------
    vertices : list of (x, y) in counter-clockwise order
    epsilon  : approximation parameter ε > 0

    Returns
    -------
    (RoutingPreprocessor, Router)
    """
    poly = SimplePolygon(vertices)
    prep = RoutingPreprocessor(poly, epsilon)
    prep.preprocess()
    router = Router(prep)
    return prep, router


__all__ = [
    "SimplePolygon",
    "RoutingPreprocessor",
    "Router",
    "build_routing_scheme",
]
