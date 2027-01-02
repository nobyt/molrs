"""Chemical name -> structure."""

import pytest

import molrs


def test_from_name():
    mol = molrs.from_name("N-(1H-indol-3-ylethyl)acetamide")
    assert molrs.to_inchi_key(mol) == molrs.to_inchi_key("CC(=O)NCCC1=CNC2=CC=CC=C12")


def test_name_to_smiles():
    assert molrs.name_to_smiles("propan-2-ol") == "CC(C)O"
    a = molrs.name_to_smiles("propan-2-ol", canonical=True)
    assert a == molrs.name_to_smiles("isopropyl alcohol", canonical=True)


def test_stereo_is_kept():
    key = molrs.to_inchi_key(molrs.from_name("(2S)-2-aminopropanoic acid"))
    assert key == molrs.to_inchi_key("C[C@H](N)C(=O)O")


def test_invalid_name():
    with pytest.raises(molrs.InvalidNameError):
        molrs.from_name("quxane")
    assert issubclass(molrs.InvalidNameError, molrs.MolrsError)


def test_unread_part():
    assert molrs.unread_part("1-[4-(quxyl)phenyl]ethanone") == "quxyl"
    assert molrs.unread_part("propan-2-ol") is None
