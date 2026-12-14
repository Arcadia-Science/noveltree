import io
import json
from pathlib import Path
import sys
import tarfile

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from bundle_s3_species_tree import write_archive


def test_s3_archive_preserves_shards_and_pins_input_versions(tmp_path):
    objects = {}
    rows = []
    for shard, og in [("00000001", "OG0000128"), ("00000000", "OG0000002")]:
        tree, mapping = f"{og}_iqt.newick", f"{og}_map.link"
        objects[tree] = b"(a:1,b:1);\n"
        objects[mapping] = b"a A\nb B\n"
        rows.append([shard, ["bucket", "trees/" + tree, "v1"], ["bucket", "maps/" + mapping, "v1"]])

    class Store:
        version = "v1"

        def get_object(self, Bucket, Key, IfMatch):
            assert Bucket == "bucket"
            if IfMatch != self.version:
                raise RuntimeError("Object has changed")
            return {"Body": io.BytesIO(objects[Key.split("/")[-1]])}

    store = Store()
    manifest = tmp_path / "input.jsonl"
    manifest.write_text("".join(json.dumps(row) + "\n" for row in rows))
    output = tmp_path / "archive.tar"
    write_archive(manifest, output, store)
    with tarfile.open(output) as archive:
        assert all(m.isfile() for m in archive.getmembers())
        for name, data in objects.items():
            assert archive.extractfile(name).read() == data
        for (shard, tree, mapping) in rows:
            tree_name, map_name = Path(tree[1]).name, Path(mapping[1]).name
            assert archive.extractfile(f"speciesrax_inputs_{shard}.tsv").read().decode() == (
                "orthogroup\tgene_tree\tmapping\n" + f"{tree_name.split('_')[0]}\t{tree_name}\t{map_name}\n"
            )
    previous = output.read_bytes()
    store.version = "v2"
    with pytest.raises(RuntimeError, match="changed"):
        write_archive(manifest, output, store)
    assert output.read_bytes() == previous
    manifest.write_text(json.dumps(rows[0]) + "\n" + json.dumps(rows[0]))
    with pytest.raises(ValueError, match="duplicate"):
        write_archive(manifest, output, store)
