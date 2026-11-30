# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 Yuanmai Zheng
"""Small deterministic sufficient-moment inputs for fitting and admission branches."""
import json
from pathlib import Path
import numpy as np

EXPECTED = {
    'compatible': ('IDENTIFIED', 'PASS'),
    'zero': ('ZERO_SIGNAL', 'UPSTREAM_REFUSAL_PRESERVED'),
    'no_denominator': ('RANK_DEFICIENT', 'UPSTREAM_REFUSAL_PRESERVED'),
    'delete_one': ('JACKKNIFE_FAILED', 'UPSTREAM_REFUSAL_PRESERVED'),
    'incompatible': ('MOMENT_MODEL_MISFIT', 'MOMENT_MODEL_MISFIT'),
    'unknown_shape': ('COMPATIBILITY_UNRESOLVED', 'COMPATIBILITY_UNRESOLVED'),
    'broken_identity': ('MOMENT_IDENTITY_VIOLATION', 'UPSTREAM_REFUSAL_PRESERVED'),
    'few_chains': ('INSUFFICIENT_SEEDS', 'UPSTREAM_REFUSAL_PRESERVED'),
}

def sample(name):
    if name in ('bcc-fe', 'crsbr'):
        folder = Path(__file__).parent / 'data' / name
        cfg = json.loads((folder/'inputs.json').read_text())
        rows = []
        for i in range(len(cfg['seed_ids'])):
            with np.load(folder/f'chain-{i}.npz', allow_pickle=False) as data:
                rows.append(dict(data))
        return rows, cfg['seed_ids'], cfg['kb'], cfg['dt']

    if name not in EXPECTED:
        raise ValueError('unknown test case')
    rows = []
    frames = 32
    for i in range(4 if name=='few_chains' else 6):
        n = np.zeros((frames,7))
        d = np.zeros_like(n)
        d[:,4] = (0.75,1.0,1.25)[i//2] if name=='delete_one' else 1.
        n[:,4] = d[:,4] * (1+(i-2)/64.) + np.tile([-.125,.125],frames//2)
        if name=='no_denominator':
            d[:]=0.
        if name=='incompatible':
            n[:,5]=1.
        if name=='broken_identity':
            n[:,0]=1.
        row=dict(N=n,D=d,U_fixed=np.ones_like(d), ns=np.full(frames,3),
                 SS=np.tile(np.eye(3),(frames,1,1)), FS=np.zeros((frames,3,3)),
                 shell_N=np.zeros((frames,4,1)),shell_D=np.zeros((frames,4,1)),
                 shell_w=np.ones((frames,1)),shell_SS=np.zeros((frames,1,3,3)),
                 shell_AN=np.zeros((frames,1,3,3)),shell_cuts=np.empty(0),
                 force_norm=np.full(frames,0. if name=='zero' else 1.),
                 frame_index=np.arange(frames), gcomp_terms_per_frame=np.full(frames,6))
        if name=='unknown_shape':
            del row['gcomp_terms_per_frame']
        rows.append(row)
    return rows,list(range(len(rows))),1.,1.
