import json
import runpy
from pathlib import Path
import pandas as pd
import pytest
from amp_omics.cli import run
from amp_omics.specificity import scan
from amp_omics.calibration import compare_profiles, concordance
from amp_omics.io import read_table


def test_demo(tmp_path):
    gen=runpy.run_path(str(Path(__file__).parents[1]/'examples/generate_demo.py'))['generate']
    inputs=tmp_path/'inputs'; outputs=tmp_path/'outputs'; gen(inputs); run(inputs,outputs)
    ranks=pd.read_csv(outputs/'relative_profiles.csv')
    assert len(ranks)==16 and not ranks.duplicated(['organism_id','peptide_id']).any()
    assert ranks.query("organism_id=='TOY_B'").mechanistic_scope.str.startswith('intrinsic only').all()
    assert ranks.query("evidence_status=='UNMEASURED'").ic50_um.isna().all()
    context=pd.read_csv(outputs/'organism_context.csv')
    assert (context.unknown_exposure==1).all()
    assert (context.direct_contact_up_any==2).all()
    meta=json.loads((outputs/'run_metadata.json').read_text()); assert meta['structural_qc']=='PASS'
    assert meta['reference_recovery_is_independent_validation'] is False
    with pytest.raises(FileExistsError): run(inputs,outputs)


def test_pattern_modes():
    assert scan('ADAG','internal','A','DG')==pytest.approx(2/3)
    assert scan('ADAG','n_terminal','','A')==1
    assert scan('ADAG','c_terminal','A','')==0


def test_ties_and_missing():
    features=pd.DataFrame({'peptide_id':list('abcd'),'x':[0,1,2,0],'constant':[1]*4,'missing':[0,1,2,None]})
    anchors=pd.DataFrame({'peptide_id':list('abc'),'anchor_class':['strong','intermediate','weak'],'ic50_um':[1,2,3]})
    result=compare_profiles(features,anchors,{'test':['x','constant','missing']}).set_index('peptide_id')
    assert result.loc['a','relative_rank']==result.loc['d','relative_rank']==1
    assert result.loc['a','excluded_features']=='constant;missing'
    assert result.loc['b','nearest_profile']=='intermediate'
    assert concordance(features,anchors,['x']).spearman_rho.iloc[0]==pytest.approx(1)


def test_duplicate_input(tmp_path):
    p=tmp_path/'a.csv'; p.write_text('id,x\na,1\na,2\n')
    with pytest.raises(ValueError): read_table(p,['id','x'],['id'])
