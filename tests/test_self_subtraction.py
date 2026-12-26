from pyteomics.auxiliary.structures import BasicComposition


def test_self_subtraction():
    composition = BasicComposition({"C": 2, "H": 6})
    original = composition
    composition -= composition
    assert original is composition
    assert not composition
