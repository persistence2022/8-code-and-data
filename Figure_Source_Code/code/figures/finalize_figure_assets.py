
from pathlib import Path
import csv,json,hashlib,shutil,sys
from pypdf import PdfReader,PdfWriter,Transformation
stage=Path(__file__).resolve().parents[2]
folder=stage/'figures'/sys.argv[1];stem=sys.argv[2]
r=json.loads((folder/'figure_parameters.json').read_text(encoding='utf-8'))
raw=folder/(stem+'_matlab_vector.pdf')
if not raw.exists():

    shutil.copy2(folder/(stem+'.pdf'),raw)
reader=PdfReader(raw);assert len(reader.pages)==1
page=reader.pages[0];tw,th=[v*72/25.4 for v in r['FinalSize_mm']]
w,h=map(float,[page.mediabox.width,page.mediabox.height])
assert w<=tw+0.1 and h<=th+0.1,(w,h,tw,th)
writer=PdfWriter();target=writer.add_blank_page(tw,th)
target.merge_transformed_page(page,Transformation().translate((tw-w)/2,(th-h)/2))
writer.add_metadata({'/Title':stem,'/Producer':'MATLAB MATLAB vector export; pypdf canvas padding only',
 '/Subject':'Vector content unchanged in scale; exact physical canvas.'})
with (folder/(stem+'.pdf')).open('wb') as f:writer.write(f)
receipt={'input':raw.name,'input_sha256':hashlib.sha256(raw.read_bytes()).hexdigest(),
 'input_size_pt':[w,h],'final_size_mm':r['FinalSize_mm'],'translation_pt':[(tw-w)/2,(th-h)/2],
 'rescaling':False,'rasterization':False,'operation':'Add white page margins around MATLAB vector content.'}
(folder/'canvas_receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
print(json.dumps(receipt))
