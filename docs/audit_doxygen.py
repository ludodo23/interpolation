"""Report missing Doxygen descriptions per language; --strict enforces coverage."""
import argparse
import pathlib
import xml.etree.ElementTree as ET

p = argparse.ArgumentParser()
p.add_argument("--strict", action="store_true")
args = p.parse_args()
missing = 0
for lang, directory in (("EN", "doxygen/xml"), ("FR", "doxygen-fr/xml")):
    root = pathlib.Path(directory)
    if not (root / "index.xml").exists():
        raise SystemExit(f"Missing XML index: {root}")
    total = gaps = 0
    for path in sorted(root.glob("*.xml")):
        tree = ET.parse(path)
        for node in tree.findall(".//compounddef") + tree.findall(".//memberdef"):
            if node.get("prot", "public") != "public":
                continue
            if node.get("kind") not in {"class", "struct", "function", "enum", "typedef", "variable"}:
                continue
            total += 1
            descriptions = [node.find("briefdescription"), node.find("detaileddescription")]
            if not any(d is not None and "".join(d.itertext()).strip() for d in descriptions):
                gaps += 1
                print(lang, "missing:", node.findtext("qualifiedname") or node.findtext("compoundname") or node.findtext("name"))
    missing += gaps
    print(f"{lang}: {total-gaps}/{total} extracted declarations with descriptions")
print("This inventory measures description presence, not translation quality or parameter completeness.")
if args.strict and missing:
    raise SystemExit(1)
