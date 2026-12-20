import argparse
import math
import re
import struct
import xml.etree.ElementTree as ET
from pathlib import Path

import pymupdf as fitz


def pack(fmt, *values):
    return struct.pack("<" + fmt, *values)


def coords(d, matrix):
    a, b, c, d0, e, f = matrix
    def convert(x, y):
        return round(100 * (x*a + y*c + e)), round(100 * (x*b + y*d0 + f))
    tokens = re.findall(r"[A-Za-z]|[-+]?(?:\d*\.\d+|\d+)(?:[Ee][-+]?\d+)?", d)
    i = 0
    while i < len(tokens):
        if tokens[i].isalpha():
            cmd = tokens[i]
            i += 1
        if cmd == "Z":
            yield 61, ()
            x, y = start
        elif cmd in ("M", "L"):
            x, y = map(float, tokens[i:i+2])
            i += 2
            yield (27 if cmd == "M" else 54), convert(x, y)
            if cmd == "M":
                start = (x, y)
            cmd = "L"
        elif cmd in ("H", "V"):
            if cmd == "H":
                x = float(tokens[i])
            else:
                y = float(tokens[i])
            i += 1
            yield 54, convert(x, y)
        elif cmd == "C":
            q = list(map(float, tokens[i:i+6]))
            i += 6
            x, y = q[4:6]
            yield 5, convert(*q[:2]) + convert(*q[2:4]) + convert(x, y)
        else:
            raise ValueError(f"Unsupported SVG path command {cmd}")


def emf(tree):
    _, _, width, height = map(float, tree.get("viewBox").split())
    w, h = round(100*width), round(100*height)
    box = (0, 0, w-1, h-1)
    fw, fh = round(width*2540/72), round(height*2540/72)
    records, objects = [], {}

    def send(tag, fmt="", *values):
        data = pack(fmt, *values)
        records.append(pack("II", tag, 8+len(data)) + data)

    def select(tag, fmt, *values):
        key = (tag, values)
        if key not in objects:
            objects[key] = len(objects)+1
            send(tag, "I"+fmt, objects[key], *values)
        send(37, "I", objects[key])

    def colour(value):
        assert re.fullmatch("#[0-9A-Fa-f]{6}", value), value
        return int.from_bytes(bytes.fromhex(value[1:]), "little")

    send(17, "I", 8)
    send(9, "ii", w, h)
    send(11, "ii", w, h)
    send(18, "I", 1)
    refs = {}
    for item in tree:
        name = item.tag.split("}")[-1]
        if name == "defs":
            refs.update({p.get("id"): p.get("d","") for p in item})
            continue
        if name == "use":
            path = refs[item.get("{http://www.w3.org/1999/xlink}href")[1:]]
        elif name == "path":
            path = item.get("d","")
        else:
            raise ValueError(name)
        if not path:
            continue
        transform = item.get("transform", "matrix(1,0,0,1,0,0)")
        m = list(map(float, transform[7:-1].split(",")))
        assert len(m)==6
        scale = 100*math.hypot(*m[:2])
        interior = item.get("fill","#000000")
        border = item.get("stroke","none")
        assert all(float(item.get(k,"1"))==1 for k in ("opacity","fill-opacity","stroke-opacity"))
        assert (interior=="none") != (border=="none")
        if interior != "none":
            select(39, "III", 0, colour(interior), 0)
            send(19, "I", 1 if item.get("fill-rule")=="evenodd" else 2)
            operation = 62
        else:
            width_px = max(1, round(float(item.get("stroke-width","1"))*scale))
            dashes = [max(1,round(scale*float(q))) for q in item.get("stroke-dasharray","").split(",") if q]
            cap = {"butt":512,"round":0,"square":256}[item.get("stroke-linecap","butt")]
            join = {"bevel":4096,"round":0,"miter":8192}[item.get("stroke-linejoin","miter")]
            style = 65536 | cap | join | (7 if dashes else 0)
            select(95, "I"*(10+len(dashes)), 0,0,0,0,style,width_px,0,colour(border),0,len(dashes),*dashes)
            operation = 64
        send(59)
        for typ, v in coords(path, m):
            if typ == 61:
                send(61)
            elif typ == 5:
                send(5, "4iI6i", *box, 3, *v)
            else:
                send(typ, "2i", *v)
        send(60)
        send(operation, "4i", *box)
    send(37, "I", 0x80000005)
    send(37, "I", 0x80000008)
    for n in objects.values():
        send(40, "I", n)
    send(14, "3I", 0,0,20)
    body = b"".join(records)
    header = pack("2I4i4i4I2H3I2i2i3I2i",1,108,*box,0,0,fw,fh,0x464D4520,65536,
                  108+len(body),len(records)+1,len(objects)+1,0,0,0,0,
                  72000,72000,254,254,0,0,0,254000,254000)
    assert len(header)==108
    return header+body


def export_pdf(f, out):
    with fitz.open(f) as doc:
        assert len(doc)==1
        page = doc[0]
        assert not page.get_images()
        image = page.get_svg_image(text_as_path=True)
        tree = ET.fromstring(image)
        width, height = page.rect.width*25.4/72, page.rect.height*25.4/72
        image = re.sub(r'width="[^"]+" height="[^"]+"',
                       f'width="{width:.5f}mm" height="{height:.5f}mm"',image,count=1)
        data = emf(tree)
    out.mkdir(parents=True,exist_ok=True)
    (out/f.with_suffix(".svg").name).write_text(image,encoding="utf8",newline="\n")
    (out/f.with_suffix(".emf").name).write_bytes(data)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description="Export outlined SVG and native EMF paths from the six final PDF plots.")
    parser.add_argument("--root",type=Path,required=True,help="Directory containing Figures and Supplementary_Figures")
    parser.add_argument("--out",type=Path,required=True,help="Directory for vector outputs")
    args = parser.parse_args()
    for i in ("6","S2","S5","S13","S14","S15"):
        part = "Supplementary_Figures" if i.startswith("S") else "Figures"
        export_pdf(args.root/part/f"Figure_{i}.pdf",args.out/part)
