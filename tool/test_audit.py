import unittest

from composition_audit import bounds, paired, summarize


class AuditTest(unittest.TestCase):
    def setUp(self):
        self.x = [
            dict(
                sample="a",
                cell="1",
                count=3,
                call="target",
                keep=1,
                after="target",
                alt=1,
                reference="positive",
            ),
            dict(
                sample="a",
                cell="2",
                count=1,
                call="other",
                keep=1,
                after="reject",
                alt=0,
                reference="negative",
            ),
            dict(
                sample="b",
                cell="1",
                count=2,
                call="target",
                keep=1,
                after="reject",
                alt=1,
                reference="positive",
            ),
            dict(
                sample="b",
                cell="2",
                count=2,
                call="reject",
                keep=1,
                after="other",
                alt=0,
                reference="unknown",
            ),
            dict(
                sample="b",
                cell="3",
                count=1,
                call="other",
                keep=0,
                after="",
                alt=0,
                reference="negative",
            ),
        ]
        self.p = [{"pair": "p", "acute": "a", "recovery": "b"}]

    def test_bounds(self):
        self.assertEqual(bounds(10, 3, 7, 3, 10)["side"], "inside")
        self.assertEqual(bounds(10, 3, 7, 2, 3)["labels_to_relax"], 4)
        self.assertEqual(bounds(10, 3, 7, 1, 5)["side"], "below")
        self.assertEqual(bounds(4, 0, 0, 1, 2)["width_pp"], 100)
        self.assertRaises(ValueError, bounds, 2, 1, 2, 1, 2)

    def test_rejections(self):
        a, b = summarize(self.x, after="after")
        self.assertEqual(a["reject_negative"], 1)
        self.assertEqual(b["reject_positive"], 2)
        self.assertEqual(b["recovery_pct"], 0)
        self.assertEqual(b["kept_unknown_pct"], 50)
        self.assertIsNone(b["fpr_pct"])
        self.assertEqual(b["reclassification_pp"], -50)

    def test_empty_and_unresolved(self):
        b = summarize([{**self.x[0], "keep": False}])[0]
        self.assertEqual(b["source_side"], "undefined")
        self.assertIsNone(b["estimate_pct"])
        self.assertEqual(b["recovery_pct"], 0)
        self.assertIsNone(b["conditional_recovery_pct"])
        b = summarize([dict(self.x[0], reference="unknown")])[0]
        self.assertIsNone(b["recovery_pct"])
        self.assertEqual(b["source_coverage_pct"], 0)

    def test_selection(self):
        d = summarize(self.x, keep="alt")[0]
        self.assertEqual(d["source_side"], "above")
        self.assertEqual(d["kept_side"], "inside")
        self.assertEqual(d["negative_selection_pp"], 25)
        self.assertEqual(d["selection_pp"], 25)
        self.assertEqual(d["reclassification_pp"], 0)

    def test_pair(self):
        x = summarize(self.x)
        y = summarize(self.x, "alt")
        z = paired(x, y, self.p)[0]
        self.assertEqual(z["first_pp"], -25)
        self.assertEqual(z["second_direction"], "flat")
        self.assertFalse(z["same_direction"])
        self.assertEqual(z["compression_pct"], 100)
        self.assertIsNone(paired(y, x, self.p)[0]["amplitude_ratio"])
        with self.assertRaises(ValueError):
            paired(x, y, self.p * 2)
        with self.assertRaises(ValueError):
            paired(x, y, [dict(self.p[0], recovery="t")])

    def test_rna_only(self):
        rows = [{k: v for k, v in d.items() if k != "reference"} for d in self.x]
        a = summarize(rows)
        b = summarize(rows, "alt")
        self.assertFalse(a[0]["has_reference"])
        self.assertNotIn("tp", a[0])
        self.assertNotIn("source_change_upper_pp", paired(a, b, self.p)[0])
        self.assertAlmostEqual(a[0]["estimate_pct"], 75)

    def test_keys(self):
        self.assertRaises(ValueError, summarize, self.x + [self.x[0]])
        for k, v in [
            ("sample", " "),
            ("cell", ""),
            ("call", "UNK"),
            ("count", -0.5),
            ("reference", ""),
            ("keep", "?"),
        ]:
            with self.assertRaises(ValueError):
                summarize([{**self.x[0], k: v}])
        self.assertRaises(ValueError, summarize, [])

    def test_compression_with_reversal(self):
        a = summarize(self.x)
        b = summarize(self.x)
        b[1]["calls"] = 4
        t = paired(a, b, self.p)[0]
        self.assertEqual(t["second_direction"], "up")
        self.assertEqual(t["compression_pct"], 0)
        self.assertFalse(t["same_direction"])

    def test_weighted_rows_match_single_cells(self):
        expanded = [
            dict(item, count=1, cell=f"{item['cell']}-{i}")
            for item in self.x
            for i in range(item["count"])
        ]
        self.assertEqual(summarize(self.x, after="after"), summarize(expanded, after="after"))

    def test_unknowns_can_leave_retained_interval_uninformative(self):
        rows = [dict(r, keep=(r["reference"] == "positive")) for r in self.x]
        a = summarize(rows)[0]
        self.assertEqual(a["source_side"], "above")
        self.assertEqual(a["kept_side"], "inside")
        self.assertIsNone(a["fpr_pct"])
        self.assertEqual(a["kept_upper"], 100)

    def test_pairs_require_equal_source_counts(self):
        original = summarize(self.x)
        changed = summarize(self.x, "alt")
        changed[0]["source_calls"] -= 1
        with self.assertRaises(ValueError):
            paired(original, changed, self.p)

    def test_empty_mask_has_no_direction(self):
        original = summarize(self.x)
        filtered = summarize([dict(r, keep=False) for r in self.x])
        result = paired(original, filtered, self.p)[0]
        self.assertEqual(result["second_direction"], "undefined")
        self.assertIsNone(result["shift_pp"])
        self.assertIsNone(result["compression_pct"])

    def test_short_input_row(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory

        from composition_audit import records

        with TemporaryDirectory() as folder:
            data = Path(folder) / "sample.csv"
            data.write_text("sample,cell,keep,call\nx,a,1\n", encoding="utf8")
            with self.assertRaisesRegex(ValueError, "line 2"):
                list(records(data))


if __name__ == "__main__":
    unittest.main()
