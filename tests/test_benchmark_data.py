"""The benchmark data ships xz-compressed in metaboenrich/benchmark_data/ and must
decompress to exactly the files exported from the CTD package."""
import hashlib
import lzma
import unittest

from metaboenrich import benchmark

EXPECTED = {
    "thistlethwaite2020.csv": (5_077_791, "129c683f83e25a0facd2f397cb354e751bc3cf68ad0a9da8533d5b7abfb55d9a"),
    "miller2015.csv": (3_449_727, "d5ab4c59d8fb15c07caedba504e81db7754acc2f2ab9406ec656eab48bb3c80c"),
    "cohorts_coded.tsv": (9_777, "32818c7aeca3e9622a4d3feedcce27d2084e1c06367c7bec15089a819e4310e8"),
}


class BenchmarkDataTest(unittest.TestCase):
    def test_files_decompress_to_the_exported_bytes(self):
        for name, (size, sha) in EXPECTED.items():
            with self.subTest(name=name):
                path = benchmark.data_file(name)
                self.assertEqual(path.suffix, ".xz")
                raw = lzma.decompress(path.read_bytes())
                self.assertEqual(len(raw), size)
                self.assertEqual(hashlib.sha256(raw).hexdigest(), sha)

    def test_loaders_read_the_shipped_data(self):
        z, ann, cohorts = benchmark.load_t2020()
        self.assertEqual(z.shape, (1364, 545))
        self.assertEqual(len(ann), 1364)
        self.assertIn("pku", cohorts)
        z, ann, cohorts = benchmark.load_miller()
        self.assertEqual(len(z), len(ann))
        self.assertEqual(z.shape[1], sum(len(s) for s in cohorts.values()))

    def test_plain_file_is_used_when_no_xz(self):
        import tempfile
        from pathlib import Path
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(benchmark.data_file("miller2015.csv", d), Path(d) / "miller2015.csv")


if __name__ == "__main__":
    unittest.main()
