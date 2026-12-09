# Authors: LI HANGFENG, WANG WEI
"""Exact radial reduction of the isotropic two-polarization VECTOR Debye model.

Three complex dipole-field components, not a scalar equivalent PSF. Verified
against the existing full angular vector renderer and finite-pixel integration.
z/r interpolation accelerates repeated fits; no true position enters fitting.
"""
from pathlib import Path
import json,hashlib
import numpy as np
from scipy.special import jv
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import CubicSpline
from numba import njit
ROOT=Path(__file__).resolve().parent
SCHEMA='vector-v2-upper-exp-plus-ikuz-lower-exp-minus-ikuz'


@njit(cache=True)
def interpolate_pixels(table,zs,radii,pw,zmin,dz,dr):
    nz=len(zs);npix=radii.shape[0];nq=radii.shape[1]
    out=np.zeros((nz,4,npix))
    for iz in range(nz):
        az=(zs[iz]-zmin)/dz;j=int(np.floor(az))
        j=max(1,min(j,table.shape[0]-3));v=az-j
        zw=np.empty(4)
        zw[0]=-v*(v-1)*(v-2)/6
        zw[1]=(v+1)*(v-1)*(v-2)/2
        zw[2]=-(v+1)*v*(v-2)/2
        zw[3]=(v+1)*v*(v-1)/6
        for p in range(npix):
            a=0.;b=0.;cc=0.
            for q in range(nq):
                ar=radii[p,q]/dr;i=int(np.floor(ar));u=ar-i
                i=max(0,min(i,table.shape[1]-2))
                # Cubic Hermite radial interpolation. Derivatives are precomputed
                # from a global cubic spline; endpoint r=0 is well behaved.
                h00=2*u**3-3*u*u+1;h10=u**3-2*u*u+u
                h01=-2*u**3+3*u*u;h11=u**3-u*u
                vals=np.empty(3)
                for k in range(3):
                    value=0.
                    for zi in range(4):
                        iztable=j-1+zi
                        value+=zw[zi]*(h00*table[iztable,i,k,0]+h10*dr*table[iztable,i,k,1]+h01*table[iztable,i+1,k,0]+h11*dr*table[iztable,i+1,k,1])
                    vals[k]=value
                a+=pw[q]*vals[0];b+=pw[q]*vals[1];cc+=pw[q]*vals[2]
            out[iz,0,p]=max(0.,2*(a+b))
            out[iz,1,p]=max(0.,2*(a-b))
            out[iz,2,p]=max(0.,2*(a-cc))
            out[iz,3,p]=max(0.,2*(a+cc))
    return out


def build(c):
    metadata={k:c[k] for k in ['index','numerical_aperture','emission_wavelength_nm','angular_nodes_u','radial_step_nm','radial_z_step_nm','radial_max_nm','z_search_min_nm','z_search_max_nm']}
    metadata['schema']=SCHEMA
    key=hashlib.sha256(json.dumps(metadata,sort_keys=True).encode()).hexdigest()
    shipped=ROOT/'radial_vector_calibration.npz'
    if shipped.exists():
        with np.load(shipped) as a:
            if str(a['key'])==key:return shipped
    # Other apertures/indices get their own cache file; the shipped table is never overwritten.
    file=ROOT/'calibration'/'vector_cache'/f'radial_{key[:16]}.npz'
    file.parent.mkdir(parents=True,exist_ok=True)
    if file.exists():return file
    q,w=leggauss(c['angular_nodes_u']);lo=np.sqrt(max(0.,1-(c['numerical_aperture']/c['index'])**2))
    u=lo+(q+1)*(1-lo)/2;weights=w*(1-lo)/2*np.sqrt(u);s=np.sqrt(1-u*u)
    r=np.arange(0,c['radial_max_nm']+.1,c['radial_step_nm'])
    z=np.arange(c['z_search_min_nm']-2,c['z_search_max_nm']+2.1,c['radial_z_step_nm'])
    k=2*np.pi*c['index']/c['emission_wavelength_nm'];kr=k*s
    J0=jv(0,r[:,None]*kr);J1=jv(1,r[:,None]*kr);J2=jv(2,r[:,None]*kr)
    phase=weights[:,None]*np.exp(1j*k*u[:,None]*z[None,:])
    A=(J0*((u+1)/2)-J2*((u-1)/2))@phase
    D=(J0*((u+1)/2)+J2*((u-1)/2))@phase
    B=(J1*s)@phase
    I=(abs(A)**2+abs(D)**2+abs(B)**2)/3
    # C = sum(conj(E_lower) * E_upper) in the common camera/dipole basis.
    # Upper has exp(+i*k*u*z); lower has exp(-i*k*u*z). The old
    # conjugate-squared expression swapped the pi/2 and 3pi/2 ports.
    # The minus sign of B^2 is REQUIRED by the opposed pz pupils.
    cross=(A**2+D**2-B**2)/3
    values=np.stack([I,cross.real,cross.imag],axis=-1).transpose(1,0,2)
    deriv=CubicSpline(r,values,axis=1)(r,1)
    table=np.stack([values,deriv],axis=-1)
    np.savez_compressed(file,table=table,z_nm=z,r_nm=r,key=key,metadata_json=json.dumps(metadata,sort_keys=True))
    print('Vector radial fields ready',table.shape,flush=True)
    return file


class RadialVector:
    def __init__(self,c):
        self.c=c
        build_config=dict(radial_step_nm=2.,radial_z_step_nm=1.,radial_max_nm=1300.,z_search_min_nm=-350.,z_search_max_nm=350.)
        build_config.update(c)
        with np.load(build(build_config)) as a:
            self.table=a['table'];self.z=a['z_nm'];self.r=a['r_nm']
            self.metadata=json.loads(str(a['metadata_json']))
        q,w=leggauss(c['pixel_quadrature_nodes']);self.pw=np.outer(w,w).ravel()/4
        t=(np.arange(c['roi_pixels'])-c['roi_pixels']//2)*c['pixel_nm']
        X,Y=np.meshgrid(t,t);ox,oy=np.meshgrid(q*c['pixel_nm']/2,q*c['pixel_nm']/2)
        self.X=X.ravel()[:,None]+ox.ravel();self.Y=Y.ravel()[:,None]+oy.ravel()
    def radii(self,x,y):return np.hypot(self.X-x,self.Y-y)
    def ports(self,z,x,y):
        zs=np.atleast_1d(z).astype(float)
        if not np.isfinite(zs).all() or zs.min()<self.z[0] or zs.max()>self.z[-1]:
            raise ValueError('Requested z exceeds the vector calibration support.')
        rr=self.radii(x,y)
        if rr.max()>self.r[-2]:raise ValueError('Requested image exceeds declared radial support.')
        return interpolate_pixels(self.table,zs,rr,self.pw,self.z[0],self.z[1]-self.z[0],self.r[1]-self.r[0])
    def signal_shape(self,z,x,y):
        p=self.ports(z,x,y);return p/p.sum((1,2),keepdims=True)
