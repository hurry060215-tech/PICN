from pathlib import Path
import importlib.util
import numpy as np
def get():
 import picn_core
 assert picn_core.__version__=='2.0.0rc2'
 spec=importlib.util.spec_from_file_location('frozen_measurement',Path(__file__).with_name('measurement.py'))
 ex=importlib.util.module_from_spec(spec);spec.loader.exec_module(ex)
 q,mp,ref=ex.load();meta=ex.M.copy()
 z=ex.transform(ex.read_part(meta)[0],mp,ref).loc[q.index]
 v=meta[meta.split.eq('train')].reset_index().pivot(index='donor',columns='arm',values='gsm')
 for col,arm in [('A','IL13'),('B','IL17')]:
  np.testing.assert_allclose((z[v[arm]].values-z[v.Vehicle].values).mean(axis=1),q[col],atol=1e-10,rtol=0)
 return ex,q,meta,z
