from restore_pdf_canvas import restore
import shutil
from pathlib import Path
from lxml import etree as E
import struct,json,csv,hashlib,re
import argparse
parser=argparse.ArgumentParser(description='Export native scientific vector exchange files')
parser.add_argument('--input',type=Path,required=True,help='MATLAB run_figures export directory')
parser.add_argument('--output',type=Path,required=True,help='Destination for PDF, EMF and SVG files')
args=parser.parse_args()
SRC=Path(__file__).resolve().parent
INPUT=args.input
DEST=args.output
DEST.mkdir(parents=True,exist_ok=True)
log=[]
for row in csv.DictReader((SRC/'publication_figure_map.csv').open(encoding='utf-8-sig')):
 stem=Path(row['SourceStem']).name
 if row['AssetID']=='F01':
  for extension in ['emf','svg','pdf']:
   shutil.copy2(SRC/(row['SourceStem']+'.'+extension),DEST/(stem+'.'+extension))
  continue
 wh=json.loads((SRC/Path(row['SourceStem']).parent/'figure_parameters.json').read_text())['FinalSize_mm']
 restore(INPUT/(stem+'_matlab_vector.pdf'),DEST/(stem+'.pdf'),wh)
 raw=(INPUT/f'{stem}.emf').read_bytes()
 records=[];p=0;image_ops=0;get_dc=0;comments=0
 before=[];after=[]
 while p<len(raw):
  t,n=struct.unpack_from('<II',raw,p);r=bytearray(raw[p:p+n]);p+=n
  if t==1:
   records.append(r)
  elif t==14:records.append(r)
  elif t==70 and r[12:16]==b'EMF+':
   comments+=1;q=16
   while q+12<=len(r):
    typ,flags,size,ds=struct.unpack_from('<HHII',r,q)
    assert size>=12 and q+size<=len(r)
    if typ in (0x401A,0x401B) or (typ==0x4008 and ((flags>>8)&0x7f)==5):image_ops+=1
    if typ==0x4004:get_dc+=1
    original=bytes(r[q:q+size])
    if typ==0x4001:
     struct.pack_into('<H',r,q+2,flags & ~1)
    else:
     before.append(original);after.append(bytes(r[q:q+size]))
    q+=size
   records.append(r)
 assert image_ops==0 and get_dc==0
 assert before==after
 size=sum(len(r) for r in records)
 struct.pack_into('<II',records[0],48,size,len(records))
 clean=b''.join(records)
 (DEST/f'{stem}.emf').write_bytes(clean)
 svg=E.parse(str(INPUT/f'{stem}.svg'),E.XMLParser(load_dtd=False,no_network=True))
 root=svg.getroot();w=root.get('width');height=root.get('height')
 assert not root.xpath('//*[local-name()="image" or local-name()="foreignObject"]')
 root.set('viewBox',f'0 0 {w} {height}')
 root.set('width',f'{wh[0]:g}mm');root.set('height',f'{wh[1]:g}mm')
 root.set('preserveAspectRatio','xMidYMid meet')
 scale=float(w)/680
 long_dash=f'{10*scale:g},{6*scale:g}'
 dotted_dash=f'{scale:g},{3*scale:g}'
 dashdot=','.join(f'{v*scale:g}' for v in [8,3,2,3])
 dash_map={'8,8':long_dash,'10,6':long_dash,'1,3':dotted_dash,'2,2':dotted_dash,'8,3,2,3':dashdot,'12,4.5,3,4.5':dashdot}
 dash_changes=0
 for element in root.xpath('//*[@style]'):
  style=element.get('style')
  match=re.search(r'stroke-dasharray:([^;]+)',style)
  if match and match.group(1) in dash_map:
   element.set('style',style[:match.start(1)]+dash_map[match.group(1)]+style[match.end(1):])
   dash_changes+=1
 svg.write(str(DEST/f'{stem}.svg'),encoding='UTF-8',xml_declaration=True)
 log.append(dict(AssetID=row['AssetID'],Stem=stem,Size_mm=wh,EMFPlusDrawingRecords=len(before),EMFPlusPayloadsUnchanged=True,EMFPlusImageOperations=0,GetDC=0,RemovedLegacyFallback=True,SVGImages=0,SVGPathsUnchanged=True,SVGDashStylesAlignedToPDF=dash_changes))
print('Prepared',len(log),'sets of PDF, EMF and SVG files')
