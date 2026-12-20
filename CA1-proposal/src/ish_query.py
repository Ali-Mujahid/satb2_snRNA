from pathlib import Path
import requests,json
genes='Satb2 Grid2 St18 Ptn Ndst4 Col11a1 Sox5 Calb1 Lrmp Trib2 Peg10'.split()
q="model::SectionDataSet,rma::criteria,[failed$eqfalse],products[id$eq1],genes[acronym$in"+','.join("'"+i+"'" for i in genes)+"],rma::include,genes,specimen(donor(age)),plane_of_section,rma::options[num_rows$eq100]"
r=requests.get('https://api.brain-map.org/api/v2/data/query.json',params={'criteria':q},timeout=30)
j=r.json()
assert j['success'],r.text[:150];Path("data/ish_ages.json").write_text(r.text)
for z in j['msg']:
 a=z['specimen']['donor']
 print(z['genes'][0]['acronym'],z['id'],a['age']['name'],a['id'],a['strain'],z['plane_of_section']['name'])

ids=[str(x['id']) for x in j['msg'] if x['plane_of_section']['name']=='coronal']
p={'criteria':"model::StructureUnionize,rma::criteria,[section_data_set_id$in"+','.join(ids)+"],[structure_id$eq382],rma::include,structure,rma::options[num_rows$eq100]"}
r=requests.get('https://api.brain-map.org/api/v2/data/query.json',params=p,timeout=25)
assert r.json()['success']
Path("data/ISHCA1.json").write_bytes(r.content)
