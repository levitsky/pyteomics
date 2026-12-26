from pyteomics.auxiliary.file_helpers import OffsetIndex


def test_offset_mutations():
    index = OffsetIndex([('a', 1), ('b', 2), ('c', 3)])
    assert index.from_index(0) == 'a'
    del index['a']
    assert index.from_index(0) == 'b'
    index.move_to_end('b')
    assert index.from_index(0) == 'c'
    index.popitem()
    assert index.from_slice(slice(None)) == ['c']
    index.clear()
    assert index.from_slice(slice(None)) == []
