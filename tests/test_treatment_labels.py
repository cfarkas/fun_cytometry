"""A short group code alone cannot establish a drug identity or a concentration."""
import unittest

import cytometry
import cytometry_paper as figures


class TreatmentLabels(unittest.TestCase):
    def config(self, labels):
        return dict(groups=labels, group_order=list(labels), plot={"comparison_scope": "vehicle-and-teniposide"})

    def test_vehicle_and_teniposide_dose(self):
        cfg = self.config({"C": "DMSO", "T": "Teniposide 2.5 µM"})
        self.assertEqual(figures.treatment_rows(cfg["group_order"], cfg),
                         [("Teniposide 2.5 µM", ["−", "+"])])
        self.assertIsNone(figures.dose_design(cfg["group_order"], cfg))

    def test_ambiguous_labels_keep_condition_axis(self):
        cfg = self.config({"C": "Control", "T": "Treated", "N": "Knockdown", "D": "Double"})
        self.assertEqual(figures.treatment_rows(cfg["group_order"], cfg), [])
        self.assertIsNone(figures.dose_design(cfg["group_order"], cfg))
        self.assertNotIn(("T", "D"), cytometry.displayed_comparison_pairs(cfg))

    def test_explicit_doses_with_arbitrary_group_codes(self):
        cfg = self.config({"vehicle": "Vehicle", "a": "SP2509 1 µM", "b": "Teniposide 2.5 µM",
                           "both": "SP2509 1 µM then teniposide 2.5 µM"})
        design = figures.dose_design(cfg["group_order"], cfg)
        self.assertEqual(design["drug"], "SP2509")
        self.assertEqual(design["teniposide_uM"], 2.5)
        self.assertEqual(design["groups"]["both"], (1., True))
        self.assertIn(("b", "both"), cytometry.displayed_comparison_pairs(cfg))
