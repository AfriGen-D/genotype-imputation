import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "templates" / "improved"))

from generate_chunks import ChunkGenerator  # noqa: E402


class FirstChunkTest(unittest.TestCase):
    def chunks_for(self, positions):
        generator = ChunkGenerator(1000)
        with tempfile.TemporaryDirectory() as tmp:
            map_file = Path(tmp) / "target.map"
            map_file.write_text("".join(f"21\t{p}\n" for p in positions))
            generator.read_map_file(map_file)
        return generator.generate_chunks()

    def test_first_variant_is_always_inside_the_first_chunk(self):
        for first in (1, 9, 10, 11, 100, 14600000, 14600007):
            with self.subTest(first=first):
                chunk = self.chunks_for([first, first + 500])[0]
                self.assertLessEqual(chunk.start, first)
                self.assertGreaterEqual(chunk.start, 1)


if __name__ == "__main__":
    unittest.main()
