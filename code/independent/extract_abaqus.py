
from odbAccess import openOdb
import json,sys
job=sys.argv[-1]
odb=openOdb(job+'.odb',readOnly=True)
record={'job':job,'steps':{}}
for stepname,step in odb.steps.items():
    frames=[]
    for f in step.frames:
        row={'mode':getattr(f,'mode',None),'value':f.frameValue,'description':f.description,'fields':{}}
        for field in ('U','UR','RF','RM','SF','SM'):
            if field not in f.fieldOutputs:continue
            values=[]
            for v in f.fieldOutputs[field].values:
                data=v.data
                try: data=[float(x) for x in data]
                except TypeError:data=[float(data)]
                values.append({'node':getattr(v,'nodeLabel',None),'element':getattr(v,'elementLabel',None),'instance':v.instance.name,'data':data})
            row['fields'][field]=values
        frames.append(row)
    record['steps'][stepname]=frames
odb.close()
with open(job+'_fields.json','w') as f:json.dump(record,f,indent=2)
print('Extracted',job,list(record['steps']))
