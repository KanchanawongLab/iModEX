# Authors: LI HANGFENG, WANG WEI
"""Source-derived scalar pupil, independently generated complex-field calibration.

The Cartesian pupil grid, apodization and defocus are the original MATLAB code.
No PSF/reference array is read by the renderer. Cubic coefficients accelerate
repeated photon-image generation; validate.py checks them against direct sums
and the executed MATLAB source. All numerical spatial derivatives use PSFs.
"""
from pathlib import Path
import json,time
from functools import lru_cache
import numpy as np
from scipy.ndimage import spline_filter,map_coordinates
from threadpoolctl import threadpool_limits
H=Path(__file__).resolve().parent;CAL=H/'calibration';CAL.mkdir(exist_ok=True)
PHI=2*np.pi*np.arange(3)/3;PSI=np.array([0,np.pi,np.pi/2,3*np.pi/2])
METHODS=['4Pi','iModEx','ROSE-3D']
def pupil(n=1.52,na=1.33,wavelength=670.):
 if not 0<na<=n:raise ValueError('Require 0 < NA <= propagation-kernel index')
 N=492;k0=2*np.pi/wavelength;R=k0*na;k=R*np.linspace(-1+1/N,1-1/N,N);kx,ky=np.meshgrid(k,k)
 mask=np.hypot(kx,ky)<R;kz=np.sqrt(np.maximum((k0*n)**2-kx*kx-ky*ky,0))
 A=np.zeros_like(kz);A[mask]=1/np.sqrt(kz[mask]/(k0*n));A/=A.sum()
 return k,kz,A
def generate_calibration(optics=None):
 import hashlib
 o=dict(n_kernel=1.52,NA=1.33,lambda_em_nm=670.,pixel_nm=16/112.5/2*1000,roi=21);o.update(optics or {})
 cal=CAL
 if optics and o!=dict(n_kernel=1.52,NA=1.33,lambda_em_nm=670.,pixel_nm=16/112.5/2*1000,roi=21):cal=CAL/hashlib.sha256(json.dumps(o,sort_keys=True).encode()).hexdigest()[:12];cal.mkdir(exist_ok=True)
 if (cal/'real.npy').exists() and (cal/'imag.npy').exists():return cal
 k,kz,A=pupil(o['n_kernel'],o['NA'],o['lambda_em_nm']);extent=max(880.,np.ceil((o['roi']//2*o['pixel_nm']+165)/8)*8);x=np.arange(-extent,extent+.1,8.);z=np.arange(-360.,360.1,6.);T=np.exp(-1j*x[:,None]*k[None,:]);out=np.empty((len(z),len(x),len(x)),complex)
 start=time.time()
 with threadpool_limits(limits=2):
  for i,zz in enumerate(z):
   out[i]=T@(A*np.exp(-1j*kz*zz))@T.T
   if i%30==0:print(f'calibration {i+1}/{len(z)}',flush=True)
 for name,a in [('real',out.real),('imag',out.imag)]:np.save(cal/(name+'.npy'),spline_filter(a,order=3))
 (cal/'metadata.json').write_text(json.dumps(dict(source='Cartesian equations from original MATLAB scalarpsf and matlablib; no original PSF used',**o,n_sample_parameter=1.33,pupil_size=492,x_min_nm=-extent,x_step_nm=8,x_count=len(x),z_min_nm=-360,z_step_nm=6,z_count=len(z),interpolation='cubic B-spline complex field; intensity only after field interpolation',seconds=time.time()-start),indent=2),encoding='utf-8');return cal
class SourcePSF:
 def __init__(self,phase_origin=0.,normalization='per_position',optics=None,lambda_ex=640.,sample_index=1.33):
  cal=generate_calibration(optics);self.real=np.load(cal/'real.npy',mmap_mode='r');self.imag=np.load(cal/'imag.npy',mmap_mode='r');self.grid_metadata=json.loads((cal/'metadata.json').read_text());self.phase_origin=phase_origin;self.normalization=normalization
  self.pixel=(optics or {}).get('pixel_nm',16/112.5/2*1000);self.npix=(optics or {}).get('roi',21);axis=(np.arange(self.npix)-self.npix//2)*self.pixel;self.X,self.Y=np.meshgrid(axis,axis);self.kxy=2*np.pi*(optics or {}).get('NA',1.33)/lambda_ex;self.kz=2*np.pi*sample_index/lambda_ex;self.scales={}
  for method in METHODS:self.scales[method]=self.raw(method,[0,0,0],anchor=0.).sum()
 @lru_cache(maxsize=256)
 def field(self,x,y,z):
  if max(abs(x),abs(y))>165 or abs(z)>350:raise ValueError('Position outside calibrated field support')
  xmin=self.grid_metadata['x_min_nm'];coordinates=np.array([np.full(self.npix**2,(z+360)/6),(self.Y.ravel()-y-xmin)/8,(self.X.ravel()-x-xmin)/8])
  return (map_coordinates(self.real,coordinates,order=3,prefilter=False)+1j*map_coordinates(self.imag,coordinates,order=3,prefilter=False)).reshape(self.npix,self.npix)
 def raw(self,method,xyz,m=1.,v=1.,det_error=0.,exc_errors=None,anchor=0.,detector_phase_errors=None):
  x,y,z=map(float,xyz);E=self.field(x,y,z);Ec=E.conj();U=abs(E)**2
  phase=PSI.copy();phase[2:]+=det_error
  ports=np.array([2*U+2*v*np.real(E.conj()*np.exp(1j*p)*Ec) for p in phase]);ports=np.maximum(ports,0)
  if method=='4Pi':
   if detector_phase_errors is not None:ports=np.array([np.maximum(2*U+2*v*np.real(E.conj()*np.exp(1j*(p+e))*Ec),0) for p,e in zip(phase,detector_phase_errors)])
   return ports
  errors=np.zeros((3,3)) if exc_errors is None else np.asarray(exc_errors)
  excitation_phases=2*PHI if self.normalization=='historical_focus' else np.array([-2*np.pi/3,0,2*np.pi/3])
  W=[.5*(1+m*np.cos(2*(self.kz if d==2 else self.kxy)*pos+self.phase_origin+excitation_phases+errors[d])) for d,pos in enumerate([x,y,z-anchor])]
  if method=='iModEx':
   specs=[(0 if q<2 else 1,i,q) for q in range(4) for i in range(3)] if self.normalization=='historical_focus' else [(d,i,q) for d,qs in [(0,[0,1]),(1,[2,3])] for i in range(3) for q in qs]
   return np.array([W[d][i]*(ports[q] if detector_phase_errors is None else np.maximum(2*U+2*v*np.real(E.conj()*np.exp(1j*(phase[q]+detector_phase_errors[c]))*Ec),0)) for c,(d,i,q) in enumerate(specs)])
  if method=='ROSE-3D':return np.array([W[d][i]*U for d in range(3) for i in range(3)])
  raise ValueError(method)
 def signal(self,method,xyz,N=1000.,**kw):
  R=self.raw(method,xyz,**kw)
  if self.normalization=='per_position':R=R/R.sum()
  elif self.normalization=='historical_focus':R=R/self.scales[method]
  else:raise ValueError(self.normalization)
  return N*R
 def mu(self,method,t,**kw):
  t=np.asarray(t);S=self.signal(method,t[:3],N=t[3],**kw);return S+t[4]/len(S)
def images_and_derivatives(model,method,t,h=.1,**kw):
 t=np.asarray(t,float);mu=model.mu(method,t,**kw);D=[]
 for j in range(3):
  dt=np.eye(5)[j]*h;D.append((model.mu(method,t+dt,**kw)-model.mu(method,t-dt,**kw))/(2*h))
 pattern=model.background_pattern(method) if hasattr(model,'background_pattern') else np.full_like(mu,1/len(mu))
 D.extend([(mu-t[4]*pattern)/t[3],np.broadcast_to(pattern,mu.shape)])
 return mu,np.array(D).reshape(5,-1)
def precision(mu,D,nuisance=False,weights=None):
 D=D if nuisance else D[:3];w=1/mu.ravel() if weights is None else np.asarray(weights).ravel();F=(D*w)@D.T
 if np.linalg.eigvalsh(F).min()<=1e-13:return np.full(3,np.nan),F
 return np.sqrt(np.diag(np.linalg.inv(F)))[:3],F
def crlb(model,method,t,nuisance=False,**kw):
 mu,D=images_and_derivatives(model,method,t,**kw);return precision(mu,D,nuisance)[0]
