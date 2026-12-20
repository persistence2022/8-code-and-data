import argparse
import csv
import hashlib
import re
import shutil
from pathlib import Path

import pymupdf as pdf

HERE = Path(__file__).resolve().parent
COUNTS = (3, 3, 4, 3, 3, 3, 4, 4, 4, 3, 3, 4, 3, 4, 4)
SOURCE_SHA256 = (
    "5795f79490e088c6a8445f56e4484e07ad7df125b18b43b06179c74364f1ee8b",
    "9818cc143390116714c07c47491c6de38cb3ff15cf4557525726b146620a4a31",
    "4afb5f6d89f314f9fef54c6e716af39585fe4e202bc26a5cd775662c2007f416",
    "ba44aeb25205feb1b153babb5a03e2853d68a2ba16b1fc901d5328131fcb8a97",
    "c33a3050b4e7977dbdd3c12fa8795f581c8753f556388797d7de04cba82ddb8f",
    "bed17d6f2063a27fa39ff918624de277de4b67dbd2b7cf0745b554280c98c264",
    "47ed8663d21f53795232c69b143433321cb8ab103a8dd1bd79a7c8f691f3058a",
    "dd524df4268b30b4017c9344c6d78153e1da76961f4a7f5967bdded19c6285eb",
    "a1f57fdcc8a714dc1c0effc3971fc62aa8ebdf4a6b157a9bb5aa991b88f35d7e",
    "e0a672888434d65e4d3ce2f11350510ef9406b68cdc64f0750be137bcd9eedb8",
    "80bc6080fc9073c6ae94be4c24f0eeb4f27e0c72c867c7447e4a90cf54fb298c",
    "8fab9fa48fd537e8b3f3ae3008713ad372137ca4e37105b3bcddfa3417c69a95",
    "47f96090ece29a4e0c758df6dbd42bf194e7715259477dc622d4bd2f59171551",
    "de17fa524573b6a3c10a38539e788453212963e32207d4571f2c5d4a38694f5c",
    "3ace635a0120a01c0e211bc4eea6dd0ab5b41cb45a5793e1178b27eabe8c0aa8",
)


def name(i):
    return f"Figure_S{i}.pdf"


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def words(page):
    return ["".join(chr(c[0]) for c in t["chars"]) for t in page.get_texttrace()]


def replace_once(s, old, new):
    if s.count(old) != 1:
        raise ValueError(f"Expected one token, got {s.count(old)} for {old[:42]!r}")
    return s.replace(old, new, 1)


def wording(s, page, old, new):
    m = {}
    for run in page.get_texttrace():
        if run["font"] == "TimesNewRomanPSMT":
            for u, gid, *_ in run["chars"]:
                m[chr(u)] = f"{gid:04X}"

    def literal(text):
        return "<" + "".join(m[ch] for ch in text) + ">"

    return replace_once(s, literal(old), literal(new))


def adjust(i, page):
    raw = page.read_contents().decode("ascii")
    unit = float(raw.splitlines()[1].split()[0]) / 8
    runs = words(page)
    labels = COUNTS[i - 1]
    assert [t for t in runs if re.fullmatch(r"\([a-d]\)", t)] == [f"({chr(97 + k)})" for k in range(labels)]
    trace = page.get_texttrace()
    offsets = {}
    if i >= 13:
        for k in range(labels):
            x, y = trace[k]["chars"][0][2]
            offsets[k] = (8.5 - x if x < 18 else 0, 15.6 - y if y < 25 else 0)
        raw, n = re.subn(r"/F600 15[.][0-9]+ Tf", f"/F600 {11.60 / (unit*6):.8f} Tf",
                         raw, count=1)
        assert n == 1
    if i == 2:
        assert runs[3].startswith("C006") and runs[11].startswith("Lattice height")
        x, y = trace[3]["chars"][0][2]
        for k in range(3, 11):
            offsets[k] = (33.5 - x, 300.25 - y)
        x = trace[11]["chars"][0][2][0]
        for k in range(11, 21):
            offsets[k] = (33.5 - x, 0)
    if i == 14:
        assert runs[15].startswith("V03") and runs[18] == runs[21] == "k"
        x, y = trace[15]["chars"][0][2]
        for k in range(15, 18):
            offsets[k] = (52.25 - x, 43.9 - trace[k]["chars"][0][2][1])
        for k in range(18, 24):
            offsets[k] = (0, 14 if k < 21 else 22)
        offsets[runs.index("26 of 96")] = (-1.2, 0)
    if i == 5:
        raw = wording(raw, page, "Normalized restraint, ", "Normalised restraint, ")
    if i == 13:
        raw = wording(raw, page, "Mid start", "Medium start")
        assert runs[8] == "Mid start"
        offsets[8] = (-7.6, 0)

    shifted = dict(frames=0, samples=0)
    serial = -1
    matrix = re.compile(r"(?m)^6 0 0 6 ([-.\d]+) ([-.\d]+) cm$")

    def edit(block):
        nonlocal serial
        item = block[0]
        if "\nBT\n" in item:
            serial += 1
            if serial not in offsets:
                return item
            dx, dy = offsets[serial]
            if i == 14 and serial == 15:
                item = replace_once(item, "0 0.4471 0.698 rg", "0.0902 0.1412 0.1804 rg")
        elif i == 2 and "0.917647 w\n" in item and (
                "0 0.4471 0.698 RG\n" in item or "0.8353 0.3686 0 RG\n" in item):
            dx, dy = 0, -20
            shifted["frames"] += 1
        elif i == 13 and "2206.20004463 34.26638031 cm" in item:
            dx, dy = -7.6, 0
            shifted["samples"] += 1
        elif i == 14 and "69.5111084 " in item and "103.5111084 " in item:
            dx, dy = 0, 14 if "69.84693909 m" in item else 22
            shifted["samples"] += 1
        else:
            return item
        m = matrix.search(item)
        assert m
        v = f"6 0 0 6 {float(m[1])+dx/unit:.9f} {float(m[2])+dy/unit:.9f} cm"
        return item[:m.start()] + v + item[m.end():]

    if offsets:
        raw = re.sub(r"(?ms)^q\n(?:(?!^[qQ]$).)*?^Q$", edit, raw)
        assert serial >= max(offsets) and shifted["frames"] == (316 if i == 2 else 0)
        assert shifted["samples"] == (2 if i in (13, 14) else 0)
    result = raw.encode("ascii")
    def path_commands(content):
        return [line for line in content.splitlines()
                if line.endswith((b" m", b" l", b" c", b" re", b" re f", b" w"))]
    assert path_commands(result) == path_commands(page.read_contents())
    return result


def check(i, original, final, proof):
    with pdf.open(original) as src, pdf.open(final) as dest:
        assert len(src) == len(dest) == 1
        ref, page = src[0], dest[0]
        assert ref.rect == page.rect and not page.get_images()
        labels = COUNTS[i - 1]
        old = words(ref)
        new = words(page)
        substitutions = {5: {"Normalized restraint, ": "Normalised restraint, "},
                         13: {"Mid start": "Medium start"}}
        assert [substitutions.get(i, {}).get(t, t) for t in old] == new
        assert [s[3:] for s in page.get_fonts()] == [s[3:] for s in ref.get_fonts()]
        trace = page.get_texttrace()
        ix = [j for j, word in enumerate(new) if re.fullmatch(r"\([a-d]\)", word)]
        assert len(ix) == labels
        for k, j in enumerate(ix):
            t = trace[j]
            assert new[j] == f"({chr(97 + k)})"
            assert t["font"] == "TimesNewRomanPS-BoldMT" and abs(t["size"] - 11.60) < .02
            x, y = t["chars"][0][2]
            if y < 26:
                assert abs(y - 15.6) < .22
            if x < 18:
                assert abs(x - 8.5) < .1
            assert all((pdf.Rect(t["bbox"]) & pdf.Rect(q["bbox"])).get_area() == 0
                       for r, q in enumerate(trace) if r != j)
        img = page.get_pixmap(dpi=216, alpha=False)
        assert img.width > 1500 and img.height > 1000
        if proof:
            img.save(proof / f"Figure_S{i}.png")
        return dict(file=final.name, panels=labels, source_sha256=digest(original),
                    output_sha256=digest(final), text_runs=len(trace),
                    embedded_fonts=len(page.get_fonts()), raster_images=len(page.get_images()),
                    label_pt=round(trace[0]["size"], 2), proof_dpi=216)


def main():
    parser = argparse.ArgumentParser(description="Assemble all fifteen supplementary PDFs from MATLAB exports and adjust the five affected figures.")
    parser.add_argument("--source", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--proof", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Please run Python with assertions enabled.")
    source = (args.source or HERE / "PDF_inputs").resolve()
    target = args.out.resolve()
    if source == target:
        raise ValueError("The source and output directories must differ.")
    target.mkdir(parents=True, exist_ok=True)
    if args.proof:
        args.proof.mkdir(parents=True, exist_ok=True)
    rows = []
    for i in range(1, 16):
        original, final = source / name(i), target / name(i)
        if not original.is_file() or digest(original) != SOURCE_SHA256[i-1]:
            raise ValueError(f"Missing or incompatible MATLAB export for S{i}.")
        if final.resolve() == original.resolve():
            raise ValueError("Choose a new output folder.")
        if i not in (2, 5, 13, 14, 15):
            shutil.copyfile(original, final)
        else:
            with pdf.open(original) as src:
                page = src[0]
                xref, = page.get_contents()
                src.update_stream(xref, adjust(i, page))
                src.save(final, deflate=True, no_new_id=True)
        rows.append(check(i, original, final, args.proof))
        print(f"{final.name}   {rows[-1]['panels']} panels checked")
    if args.proof:
        with (args.proof / "supplementary_vector_audit.csv").open(
                "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=rows[0].keys())
            w.writeheader()
            w.writerows(rows)
    print(f"Verified {len(rows)} figures and {sum(COUNTS)} panel labels.")


if __name__ == "__main__":
    main()
