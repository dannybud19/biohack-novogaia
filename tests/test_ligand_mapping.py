import unittest

from biohack.ligand_mapping import build_ligand_mapping
from biohack.load_identifications import Identification


class LigandMappingTest(unittest.TestCase):
    def test_shared_ligand_is_deduplicated_with_all_links_retained(self):
        rows = [
            Identification("0004a", "CCO", "library1", None, "similarity", similarity_score=0.9),
            Identification("0004a", "CCO", "library2", "C0001", "mass_only"),
            Identification("0004b", "CCO", "library2", "C0001", "unscored"),
        ]
        mapping = build_ligand_mapping(rows)
        self.assertEqual(len(mapping.ligands), 1)
        self.assertEqual([link.identification for link in mapping.links], rows)
        self.assertEqual(len({link.ligand_id for link in mapping.links}), 1)
        self.assertEqual(mapping.spectra["0004a"].status, "both_libraries_same_structure")
        self.assertEqual(mapping.spectra["0004b"].status, "library2_only")
        self.assertEqual(mapping.links[2].evidence_status, "unknown")
        self.assertIsNone(mapping.links[2].identification.fragment_score)
        self.assertEqual(build_ligand_mapping(reversed(rows)).ligands, mapping.ligands)

    def test_stereoisomers_and_competing_proposals_stay_separate(self):
        rows = [
            Identification("0004a", "C[C@H](O)Cl", "library1", None, "similarity",
                           inchikey14="SAMECONNECTIVI"),
            Identification("0004a", "C[C@@H](O)Cl", "library2", "C0002", "fragment",
                           inchikey14="SAMECONNECTIVI"),
            Identification("0004b", "", "library1", None, "no_call"),
        ]
        mapping = build_ligand_mapping(rows)
        self.assertEqual(set(mapping.ligands.values()), {row.smiles for row in rows[:2]})
        self.assertNotEqual(mapping.links[0].ligand_id, mapping.links[1].ligand_id)
        competing = mapping.spectra["0004a"]
        self.assertEqual(competing.status, "competing_structures")
        self.assertEqual(set(competing.ligand_ids), set(mapping.ligands))
        self.assertEqual(mapping.spectra["0004b"].status, "no_call")
        self.assertEqual(mapping.spectra["0004b"].ligand_ids, ())
