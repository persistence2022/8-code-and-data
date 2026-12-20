import re
from pathlib import Path
from pypdf import PdfReader, PdfWriter
from pypdf.generic import RectangleObject, NameObject, DecodedStreamObject


_SYMBOL_CODES = {
    'mwb_cmr10':  {0x22: 'Δ', 0x24: 'Λ'},
    'mwb_cmmi10': {0x2C: 'α', 0x32: 'η', 0x33: 'θ', 0x35: 'κ', 0x36: 'λ'},
    'mwb_cmsy10': {0x23: '×', 0x35: '≤', 0x36: '≥', 0x3A: '≈'},
    'mwa_cmsy10': {0x31: '∞'}
}

def encode_mathematics(page):
    for obj in page['/Resources']['/Font'].values():
        font = obj.get_object()
        name = str(font['/BaseFont']).split('+')[-1]
        if name not in _SYMBOL_CODES or '/ToUnicode' not in font:
            continue
        raw = font['/ToUnicode'].get_data().decode('ascii')
        out = []
        entries = []
        state = None
        for line in raw.splitlines():
            if 'beginbfchar' in line or 'beginbfrange' in line:
                state = 'char' if 'beginbfchar' in line else 'range'
                entries = []
            elif 'endbfchar' in line or 'endbfrange' in line:
                out += [str(len(entries))+' beginbfchar', *entries, 'endbfchar']
                state = None
            elif state:
                code = [int(v,16) for v in re.findall(r'<([a-fA-F0-9]{4})>',line)]
                assert len(code)==(2 if state=='char' else 3) and '[' not in line
                lo, hi = code[0], code[-2]
                for cid in range(lo, hi+1):
                    val = code[-1]+cid-lo
                    char = _SYMBOL_CODES[name].get(val,chr(val))
                    entries.append(f'<{cid:04X}> <{ord(char):04X}>')
            else:
                out.append(line)
        stream = DecodedStreamObject()
        stream.set_data(('\n'.join(out)+'\n').encode('ascii'))
        font[NameObject('/ToUnicode')] = stream.flate_encode()



def restore(source, destination, size_mm):
    reader = PdfReader(Path(source))
    assert len(reader.pages) == 1
    page = reader.pages[0]
    head = b' '.join(page.get_contents().get_data()[:450].split())
    head = head.decode('latin1')
    matrices = re.findall(r'([-+0-9.e]+) ([-+0-9.e]+) ([-+0-9.e]+) ([-+0-9.e]+) ([-+0-9.e]+) ([-+0-9.e]+) cm',head)
    match = re.search(r'0 0 ([0-9.]+) ([0-9.]+) re f\b',head)
    assert len(matrices)>=3 and match, 'Unrecognized MATLAB canvas'
    width, height = map(float,match.groups())
    def point(x, y):
        for m in matrices[:3][::-1]:
            a, b, c, d, tx, ty = map(float, m)
            x, y = a*x+c*y+tx, b*x+d*y+ty
        return x,y
    left, top = point(0,0)
    right, bottom = point(width, height)
    W,H = [x*72/25.4 for x in size_mm]
    assert abs((right-left)/W - (top-bottom)/H) < .005
    f = min(W/(right-left),H/(top-bottom))
    dx = (W-f*(left+right))/2
    dy = (H-f*(bottom+top))/2
    transform = f'q\n{f:.12f} 0 0 {f:.12f} {dx:.12f} {dy:.12f} cm\n'.encode('ascii')
    stream=DecodedStreamObject()
    stream.set_data(transform+page.get_contents().get_data()+b'\nQ\n')
    page[NameObject('/Contents')]=stream.flate_encode()
    for part in ['/MediaBox', '/CropBox', '/TrimBox', '/ArtBox', '/BleedBox']:
        if part in page or part in ('/MediaBox','/CropBox'):
            page[NameObject(part)]=RectangleObject([0,0,W,H])
    encode_mathematics(page)
    writer = PdfWriter()
    writer.add_page(page)
    writer.add_metadata({'/Producer':'MATLAB vector graphics'})
    with Path(destination).open('wb') as stream:
        writer.write(stream)
    return [round(a,6) for a in (W,H,f,dx,dy)]

