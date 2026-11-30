# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 Yuanmai Zheng
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

from statistical_cases import EXPECTED, sample
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import statistical
from statistical.compatibility import CRITICAL_SQUARED, decide
from dump_to_moments import record_moments

@pytest.mark.parametrize('name', EXPECTED)
def test_inference_paths(name):
    rows, ids, kb, dt = sample(name)
    result = statistical.analyze(rows, ids, kb=kb, dt=dt)
    primary = result['channels'].get('CF_GMM', {})
    status = primary.get('status', result['learned_status'])
    gate = result['compatibility_gate']
    assert (status, gate['status']) == EXPECTED[name]
    assert gate['admission_allowed'] == (name == 'compatible')
    if name == 'delete_one':
        detail = result['ungated_diagnostics']['channels']['CF_GMM']
        assert detail['reason'] == 'RANK_DEFICIENT: no channel passed denominator SNR threshold'
        assert detail['jackknife_replicates_completed'] < len(ids)
    if name == 'unknown_shape':
        assert gate['reason'] == 'COMPATIBILITY_UNRESOLVED: missing summation shape'
    if name == 'incompatible':
        assert gate['score']['complete_deletions'] == len(ids)
        assert primary['temperature_K'] is None

def test_calibrated_rational_boundary():
    # Digest of the exact reduced numerator/denominator pair in the calibration artifact.
    assert hashlib.sha256(str(CRITICAL_SQUARED).encode()).hexdigest() == '9b18810bb47852acd6b1a317651a6161bb6be34940bb079185338414a733570f'
    den = CRITICAL_SQUARED.denominator
    num = CRITICAL_SQUARED.numerator
    for offset, expected in [(0,'PASS'), (1,'MOMENT_MODEL_MISFIT')]:
        score=dict(infinite=False, score_squared_numerator=str(num+offset), score_squared_denominator=str(den))
        assert decide(score)['status'] == expected

@pytest.mark.parametrize('name', ['crsbr','bcc-fe'])
def test_paper_sample_cli(tmp_path, name):
    folder = ROOT/'tests/data'/name
    rows, ids, kb, dt = sample(name)
    output = tmp_path/'result.json'
    subprocess.run([sys.executable, str(ROOT/'infer.py'), '--records', *sorted(folder.glob('chain-*.npz')),
                    '--seed-ids', *map(str,ids), '--kb', str(kb), '--dt', str(dt), '--output', str(output)],check=True)
    actual = json.loads(output.read_text())
    expected = statistical.analyze(rows,list(map(str,ids)),kb=kb,dt=dt)
    assert actual['compatibility_gate']['status'] == 'PASS'
    assert actual['channels']['CF_GMM']['status'] == 'IDENTIFIED'
    assert actual['channels']['CF_GMM']['confidence_set_K'] == expected['channels']['CF_GMM']['confidence_set_K']

def test_duplicate_seed_error():
    rows,ids,kb,dt = sample('compatible')
    with pytest.raises(ValueError,match='^BAD_INPUT$'):
        statistical.analyze(rows,[ids[0]]*len(ids),kb=kb,dt=dt)

def test_shell_mismatch_error():
    rows,ids,kb,dt = sample('compatible')
    rows[-1]['shell_cuts']=np.array([1.])
    with pytest.raises(ValueError,match='^ID_MISMATCH: shell identities differ$'):
        statistical.analyze(rows,ids,kb=kb,dt=dt)

def test_moving_graph_counts():
    pos=np.array([[[0.,0,0],[1.,0,0],[0,1,0],[0,0,1]]]*2)
    pos[1,3,2]=5.
    spin=np.tile(np.array([0.,0.,1.]),(2,4,1))
    frame=statistical.validate_frame(atom_ids=np.arange(1,5),magnetic_mask=np.ones(4,bool),
        positions=pos,cell=np.tile(20.*np.eye(3),(2,1,1)),pbc=np.ones(3,bool),spins=spin,
        spin_forces=spin.copy(),frame_index=np.array([10,20]),force_contract_confirmed=True)
    row=record_moments(frame,2.,np.array([1.25]))
    assert row['gcomp_terms_per_frame'].tolist()==[10,7]
    assert row['shell_cuts'].tolist()==[1.25]


@pytest.mark.parametrize('a,b,covariance,status', [
    (0.,0.,[[0.,0.],[0.,0.]],'ZERO_SIGNAL'),
    (1.,0.,[[0.,0.],[0.,0.]],'EMPTY_CI'),
    (1.,.1,[[.1,0.],[0.,.1]],'WEAK_DENOMINATOR'),
    (1e8,1.,[[0.,0.],[0.,0.]],'UNBOUNDED_CI'),
    (1.,2.,[[0.,0.],[0.,0.]],'IDENTIFIED'),
    (-1.,2.,[[0.,0.],[0.,0.]],'MOMENT_MODEL_MISFIT'),
])
def test_fieller_set_status(a,b,covariance,status):
    assert statistical.fieller(a,b,np.array(covariance),5)['status']==status


def test_roundoff_channel_quarantine():
    rows,ids,kb,dt=sample('compatible')
    result=statistical.analyze(rows,ids,kb=kb,dt=dt)
    channel=result['channels']['pair_l1']
    assert channel['status']=='NUMERICAL_NOISE_UNCERTIFIED'
    assert channel['temperature_K'] is None and channel['confidence_set_K']==[]


def test_dump_to_default_inference(tmp_path):
    from test_adapter import fixed_dump
    dump=tmp_path/'input.dump'
    dump.write_text(''.join(fixed_dump(step=10*i) for i in range(16)))
    records=[]
    for name in ('first','next'):
        p=tmp_path/(name+'.npz')
        cmd=[sys.executable,str(ROOT/'dump_to_moments.py'),str(dump),str(p),'--hbar','2',
             '--cutoff','3','--accept-every','10','--force-contract-confirmed']
        if records:
            cmd+=['--shell-reference',str(records[0])]
        subprocess.run(cmd,check=True)
        records.append(p)
    with np.load(records[1],allow_pickle=False) as row:
        assert np.all(row['gcomp_terms_per_frame']==10)
    output=tmp_path/'estimate.json'
    # Repeated identical records deliberately exercise the degenerate-input path.
    subprocess.run([sys.executable,str(ROOT/'infer.py'),'--records',*(records*3),'--seed-ids',
                    *map(str,range(6)),'--kb','1','--dt','1','--output',str(output)],check=True)
    result=json.loads(output.read_text())
    assert 'compatibility_gate' in result
    assert result['n_seeds']==6


def test_legacy_cli(tmp_path):
    folder=ROOT/'tests/data/bcc-fe'
    rows,ids,kb,dt=sample('bcc-fe')
    output=tmp_path/'legacy.json'
    subprocess.run([sys.executable,str(ROOT/'infer.py'),'--legacy','--records',*sorted(folder.glob('chain-*.npz')),
                    '--seed-ids',*map(str,ids),'--kb',str(kb),'--dt',str(dt),'--output',str(output)],check=True)
    sys.path.insert(0,str(ROOT/'reference'))
    import tspin
    expected=tspin.analyze(rows,list(map(str,ids)),kb=kb,dt=dt)
    actual=json.loads(output.read_text())
    assert actual['channels']['CF_GMM']['confidence_set_K']==expected['channels']['CF_GMM']['confidence_set_K']
    assert 'compatibility_gate' not in actual
