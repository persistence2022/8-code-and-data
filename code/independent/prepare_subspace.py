from pathlib import Path
import json,hashlib
root=Path(__file__).resolve().parents[2]
base=root/'checks/independent/tower_jobs'
job='core_C005_T4_k2_2500_k3_Inf_a30_n8'
source=base/job/(job+'.inp')
out=base/(job+'_subspace')/(job+'_subspace.inp');out.parent.mkdir(exist_ok=True)
out.write_text(source.read_text().replace('*BUCKLE, EIGENSOLVER=LANCZOS\n5,\n','*BUCKLE, EIGENSOLVER=SUBSPACE\n10, , 30, 100\n'))
(out.parent/'variant_record.json').write_text(json.dumps({'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'variant_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'amendment':'solver_diagnostics_protocol.json; static perturbation succeeded without overconstraint or numerical warnings; Lanczos nonnegative-window also failed; extraction algorithm only changed'},indent=2))
