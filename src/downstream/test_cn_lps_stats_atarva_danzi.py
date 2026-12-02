import importlib.util
import pathlib
import sys
import tempfile
import unittest


SCRIPT_PATH = pathlib.Path(__file__).with_name("cn_lps_stats_atarva.py")
sys.path.insert(0, str(SCRIPT_PATH.parent))
SPEC = importlib.util.spec_from_file_location("cn_lps_stats_atarva", SCRIPT_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


class CombinedDanziTests(unittest.TestCase):
    def test_allele_sequences_preserve_vcf_indexes(self):
        self.assertEqual(
            MODULE._allele_sequences("CAGCAG", "CAGCAGCAG,<DEL>"),
            ["CAGCAG", "CAGCAGCAG", None],
        )

    def test_sample_values_compare_atarva_and_danzi_in_base_pairs(self):
        result = MODULE._sample_values(
            "0/1:2,3:(CAG)2,(CAG)3:20:10,10",
            ["GT", "CN", "DS", "DP", "SD"],
            "CAG",
            ["CAGCAG", "CAGCAGCAG"],
            ["CAG"],
            {},
        )
        self.assertEqual(result["lps_values"], [2, 3])
        self.assertEqual(result["atarva_lps_bp_values"], [6.0, 9.0])
        self.assertEqual(result["danzi_lps_bp_values"], [6.0, 9.0])
        self.assertEqual(
            result["atarva_danzi_pairs"],
            [(6.0, 6.0, True), (9.0, 9.0, True)],
        )

    def test_symbolic_allele_is_reported_as_missing_danzi(self):
        result = MODULE._sample_values(
            "1/1:0,0:.,.:20:10,10",
            ["GT", "CN", "DS", "DP", "SD"],
            "CAG",
            ["CAGCAG", None],
            ["CAG"],
            {},
        )
        self.assertEqual(result["danzi_lps_bp_values"], [])
        self.assertEqual(result["missing_danzi_lps"], 2)

    def test_end_to_end_appends_danzi_columns_without_moving_original_columns(self):
        record = (
            "chr1\t101\t.\tCAGCAG\tCAGCAGCAG\t.\tPASS\t"
            "MOTIF=CAG;START=100;END=106;REFCN=2\t"
            "GT:CN:DS:DP:SD\t"
            "0/1:2,3:(CAG)2,(CAG)3:20:10,10\n"
        )
        header = (
            "##fileformat=VCFv4.2\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=Genotype>\n"
            "##FORMAT=<ID=CN,Number=.,Type=Float,Description=Copy number>\n"
            "##FORMAT=<ID=DS,Number=.,Type=String,Description=Decomposition>\n"
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=Depth>\n"
            "##FORMAT=<ID=SD,Number=.,Type=Integer,Description=Support>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            vcf = pathlib.Path(directory) / "input.vcf"
            output = pathlib.Path(directory) / "output.tsv"
            vcf.write_text(header + record, encoding="utf-8")
            args = MODULE.getargs(["--vcf", str(vcf), "--out", str(output)])
            self.assertEqual(MODULE.main(args), 0)
            lines = output.read_text(encoding="utf-8").splitlines()
            columns = lines[0].split("\t")
            row = dict(zip(columns, lines[1].split("\t")))

            self.assertLess(columns.index("lps_mean"), columns.index("vcf_total_samples"))
            self.assertGreater(
                columns.index("atarva_lps_bp_mean"),
                columns.index("allele_balance_outlier_fraction"),
            )
            self.assertEqual(row["lps_mean"], "2.5")
            self.assertEqual(row["atarva_lps_bp_mean"], "7.5")
            self.assertEqual(row["danzi_lps_bp_mean"], "7.5")
            self.assertEqual(row["danzi_lps_motif_histogram"], "CAG:2")
            self.assertEqual(row["atarva_danzi_exact_lps_bp_fraction"], "1")
            self.assertEqual(row["atarva_danzi_same_canonical_motif_fraction"], "1")
            self.assertEqual(row["danzi_lps_coverage"], "1")
            self.assertEqual(row["danzi_lps_status"], "complete")


if __name__ == "__main__":
    unittest.main()
