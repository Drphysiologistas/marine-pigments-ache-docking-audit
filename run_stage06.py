from rdkit import Chem, rdBase
from rdkit.Chem import AllChem
from collections import Counter
from pathlib import Path
import csv,json,hashlib
root=Path(__file__).resolve().parent
inputs={'Astaxanthin':'Astaxanthin_3S3S_Conformers.sdf','Fucoxanthin':'Fucoxanthin_Conformers.sdf','Fucoxanthinol':'Fucoxanthinol_Conformers.sdf','Phycocyanobilin':'Phycocyanobilin_Conformers.sdf'}
rows=[]; rejects=[]
for name,f in inputs.items():
 mols=[m for m in Chem.SDMolSupplier(str(root/f),removeHs=False) if m]
 smiles=[Chem.MolToSmiles(Chem.RemoveHs(m),isomericSmiles=True) for m in mols]
 dominant,n=Counter(smiles).most_common(1)[0]
 out=Chem.SDWriter(str(root/(name+'_stereo_filtered_optimized.sdf')))
 for idx,(mol,sm) in enumerate(zip(mols,smiles)):
  if sm!=dominant:
   rejects.append({'compound':name,'original_index':idx,'reason':'distinct isomeric SMILES; excluded rather than chemically reassigned','smiles':sm})
   continue
  if not AllChem.UFFHasAllMoleculeParams(mol):
   rows.append({'compound':name,'original_index':idx,'stereo_match':True,'force_field':'UFF','converged':None,'energy_kcal_mol':None,'error':'UFF parameters unavailable'})
   continue
  mol=Chem.Mol(mol)
  ff=AllChem.UFFGetMoleculeForceField(mol)
  status=ff.Minimize(maxIts=2000,energyTol=1e-6,forceTol=1e-4)
  energy=ff.CalcEnergy()
  mol.SetProp('_Name',name+'_input_'+str(idx))
  mol.SetProp('stereochemistry_QC','dominant_SMILES_only')
  mol.SetProp('UFF_optimization_converged',str(status==0))
  mol.SetProp('UFF_energy_kcal_mol',str(energy))
  out.write(mol)
  rows.append({'compound':name,'original_index':idx,'stereo_match':True,'force_field':'UFF','converged':status==0,'energy_kcal_mol':round(energy,5),'error':''})
 out.close()
 for m in mols:
  pass
for fname,data in [('Conformer_Optimization_QC.csv',rows),('Excluded_Isomers.csv',rejects)]:
 with open(root/fname,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=(list(data[0]) if data else ['none']));w.writeheader();w.writerows(data)
summary={}
for name in inputs:
 a=[r for r in rows if r['compound']==name]
 summary[name]={'retained':len(a),'converged':sum(r['converged'] is True for r in a),'excluded_isomers':sum(r['compound']==name for r in rejects),'nonconverged':sum(r['converged'] is False for r in a),'unparameterized':sum(r['converged'] is None for r in a)}
manifest={'rdkit_version':rdBase.rdkitVersion,'source':'Stage 03 conformers','optimization':'UFF, maxIts=2000, energyTol=1e-6, forceTol=1e-4','limitations':['UFF is a molecular mechanics model, not experimental validation','SDF files are not protonation/tautomer/solvent-validated docking inputs','Energy values are not comparable across different compounds','Matching canonical isomeric SMILES does not replace validation of target structure and 3D stereochemistry','No docking or RMSD redocking has been performed'],'summary':summary}
(root/'Stage06_Manifest.json').write_text(json.dumps(manifest,indent=2))
print(json.dumps(summary,indent=2))
