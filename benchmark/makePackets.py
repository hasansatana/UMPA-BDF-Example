"""Shared, deterministic chip-domain inputs. One calibration stream, five test streams."""
import numpy as np
from scipy.io import savemat

def cn(r,shape):
    return (r.standard_normal(shape)+1j*r.standard_normal(shape))/np.sqrt(2)

def stream(seed):
    r=np.random.default_rng(seed)
    for f in range(1,51 if seed==70521 else 201):
        if f==1 or f%50==0:
            g=r.integers(-1,2,(16,8))+1j*r.integers(-1,2,(16,8))
            g=g/np.linalg.norm(g,axis=1)[:,None]
        h=cn(r,(16,16,4))/8
        x=((2*r.integers(0,2,1600)-1)+1j*(2*r.integers(0,2,1600)-1))/np.sqrt(2)
        w=cn(r,3260)
        yield g.T,h.transpose(1,2,0),x.reshape(100,16).T,w.reshape(815,4)

if __name__=='__main__':
    for seed in [70521,42,137,2024,7919,31415]:
        savemat(f'packets{seed}.mat',{key:np.stack(col,axis=-1) for key,col in zip(['g','h','x','w'],zip(*stream(seed)))})
