# tests MoorPy anchor sizing and cost functions in MoorProps

import pytest

from moorpy.MoorProps import getAnchorCost


@pytest.mark.parametrize("anchor_type", ["drag-embedment", "dea"])
def test_getAnchorCost_drag_embedment_from_loads(anchor_type):
    """getAnchorCost must size a drag embedment anchor from the design loads.

    getAnchorCost maps 'drag-embedment' to the AnchorProps key 'dea' and passes
    that on to getAnchorMass, which only accepted 'drag-embedment' and returned
    an Exception object, so the unpacking raised a TypeError.
    """
    fx = 1.0e6  # horizontal design load [N]

    matCost, instCost, decomCost, info = getAnchorCost(fx=fx, fz=0.0, type=anchor_type)

    # Vryhof Stevpris Mk6 in medium clay: UHC [kN] = 701.49*(mass [t])**0.93,
    # with a static safety factor UHC = 1.8*fx
    mass = (1.8 * fx / 1000 / 701.49) ** (1 / 0.93) * 1000  # = 2754.58 kg
    assert info["UHC"] == pytest.approx(1.8 * fx)
    assert info["Mass"] == pytest.approx(mass)
    # dea matcost_m in PointProps_default.yaml [$/kg]
    assert matCost == pytest.approx(5.705 * mass)
