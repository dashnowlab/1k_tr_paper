import importlib.util
import pathlib
import sys
import tempfile
import unittest


SCRIPT_PATH = pathlib.Path(__file__).with_name("compare_lps_atarva_danzi.py")
SPEC = importlib.util.spec_from_file_location("compare_lps_atarva_danzi", SCRIPT_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


class CompareLpsTests(unittest.TestCase):
    def test_danzi_perfect_reference_repeat(self):
        motif = "GGCGCGGAGC"
        self.assertEqual(MODULE.danzi_lps(motif * 2, [motif]), (20, motif))

    def test_danzi_interruption_splits_run(self):
        self.assertEqual(MODULE.danzi_lps("CAGCAGCAACAG", ["CAG"]), (6, "CAG"))

    def test_canonical_motif_reduces_rotates_and_reverse_complements(self):
        self.assertEqual(MODULE.canonical_motif("CAGCAG"), "AGC")
        self.assertEqual(MODULE.canonical_motif("CTG"), "AGC")

    def test_homozygous_compressed_native_values_are_duplicated(self):
        motif = "GGCGCGGAGC"
        format_keys = "GT:AL:CN:LPM:LPS:AR:DS".split(":")
        sample = f"0/0:20,20:2,2:{motif}:2:19-22,None:({motif})2"
        called, atarva, danzi = MODULE._sample_measurements(
            sample,
            format_keys,
            [motif * 2],
            [motif],
            motif,
            {},
        )
        self.assertEqual(called, 2)
        self.assertEqual([value.lps_bp for value in atarva], [20, 20])
        self.assertEqual([value.raw_repeats for value in atarva], [2, 2])
        self.assertEqual([value.canonical_repeats for value in atarva], [2, 2])
        self.assertEqual([value.lps_bp for value in danzi], [20, 20])

    def test_end_to_end_one_locus(self):
        motif = "GGCGCGGAGC"
        record = (
            f"chr1\t1435799\t.\t{motif * 2}\t.\t.\tPASS\t"
            f"AC=;AN=1;MOTIF={motif};START=1435798;END=1435818;ID=.;REFCN=2\t"
            "GT:AL:CN:LPM:LPS:AR:DS\t"
            f"0|0:20,20:2,2:{motif},{motif}:2,2:19-22,20-20:({motif})2,({motif})2\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            vcf = pathlib.Path(directory) / "input.vcf"
            out = pathlib.Path(directory) / "output.tsv"
            vcf.write_text(
                "##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
                + record,
                encoding="utf-8",
            )
            args = MODULE.build_parser().parse_args(["--vcf", str(vcf), "--out", str(out)])
            self.assertEqual(MODULE.run(args), 0)
            lines = out.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(lines), 2)
            row = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
            self.assertEqual(row["vcf_called_alleles"], "2")
            self.assertEqual(row["atarva_lps_bp_mean"], "20")
            self.assertEqual(row["danzi_lps_bp_mean"], "20")
            self.assertEqual(row["paired_exact_lps_bp_fraction"], "1")

    def test_motif_size_filtering(self):
        motifs = [
            "A",  # 1 bp (below min=2)
            "AC",  # 2 bp (at min=2)
            "CAG",  # 3 bp (inside 2..12)
            "CGCGGGGCGGGG",  # 12 bp (at max=12)
            "CCTCGCTGTGCCGCTGCCGA",  # 20 bp (above max=12)
        ]
        records = []
        for idx, motif in enumerate(motifs, start=1):
            start = idx * 100
            end = start + len(motif) * 3
            records.append(
                f"chr1\t{start + 1}\t.\t{motif * 3}\t.\t.\tPASS\t"
                f"AC=;AN=1;MOTIF={motif};START={start};END={end};ID=.;REFCN=3\t"
                "GT:AL:CN:LPM:LPS:AR:DS\t"
                f"0|0:{len(motif)*3},{len(motif)*3}:3,3:{motif},{motif}:3,3:0-0,0-0:({motif})3,({motif})3\n"
            )

        with tempfile.TemporaryDirectory() as directory:
            vcf = pathlib.Path(directory) / "input.vcf"
            out = pathlib.Path(directory) / "output.tsv"
            vcf.write_text(
                "##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
                + "".join(records),
                encoding="utf-8",
            )
            args = MODULE.build_parser().parse_args(
                [
                    "--vcf",
                    str(vcf),
                    "--out",
                    str(out),
                    "--min-motif-size",
                    "2",
                    "--max-motif-size",
                    "12",
                ]
            )
            self.assertEqual(MODULE.run(args), 0)
            lines = out.read_text(encoding="utf-8").splitlines()
            header = lines[0].split("\t")
            rows = [dict(zip(header, line.split("\t"))) for line in lines[1:]]
            self.assertEqual(
                [row["catalog_motif"] for row in rows],
                ["AC", "CAG", "CGCGGGGCGGGG"],
            )
            self.assertEqual([int(row["catalog_motif_length"]) for row in rows], [2, 3, 12])

    def test_motif_size_bounds_validation(self):
        with self.assertRaises(ValueError):
            MODULE._validate_motif_size_bounds(0, 12)
        with self.assertRaises(ValueError):
            MODULE._validate_motif_size_bounds(2, 0)
        with self.assertRaises(ValueError):
            MODULE._validate_motif_size_bounds(13, 12)


if __name__ == "__main__":
    unittest.main()
