from modules.syba.syba.syba import SybaClassifier
from rdkit.Chem import AllChem as Chem


def test_present_fragments_count_known_bits_once_and_skip_unknown():
    model = SybaClassifier()
    mol = Chem.MolFromSmiles("CC")
    bits = Chem.GetMorganFingerprint(mol, model.neighbourhood).GetNonzeroElements()
    repeated = next(bit for bit, count in bits.items() if count > 1)
    model.pNS = 0.25
    model.fragments = {repeated: (1.5, -10.0), -1: (50.0, -20.0)}

    score = model.predict_with_only_present_fragments
    assert score(smi="CC", useChiral=False) == 1.75
    assert score(mol=mol) == 1.75 + model.chiral_scores[0][0]
    assert score(smi="O", useChiral=False) == 0.0
