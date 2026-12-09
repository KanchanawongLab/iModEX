%clear all
function CRLB=lumenpsf()

na=1.33; 
mag=60;lambda=0.670; 
pix=6; 
mag=100; pix=16;  
mag=112.5;

%pix=7.2; mag=60;
%z=(0:0.1:1); % z's dimension should be 1*num_z1 
d=50; d1=[]; d2=[];

spix=pix/mag;
spix=spix./2;

fpupil=[];
%focpos=0.5;
nn1=10;
num_x=2*nn1+1;
x0=0;y0=0;
n1=1.52; n0=1.33;


k0=2*pi/lambda;
kmax=k0*na;
kmax1=na.*(2*pi/0.64);
%kmax1=kmax
close all

% using scalarczt method
% 150 will do fft in 256, fast, 300 will do fft in 512
[kx_c xx_c]=czt_getcztcoord(num_x,300);
kx=(k0*na).*kx_c;   %original na
xx=(num_x*spix/2).*xx_c;

[kxx1 kyy1]=meshgrid(kx);
[pxx1 pyy1]=meshgrid(xx);


NN=length(kx); MM=length(xx);
R=(k0*na) ;   L=(num_x*spix/2);
CTF1=circ(kxx1,kyy1,2*k0*na); 
%kz in the immersion oil
kz_c1=CTF1.*sqrt((k0*n1)^2-kxx1.^2-kyy1.^2);
%kz in the medium
kz_c2=CTF1.*sqrt((k0*n0)^2-kxx1.^2-kyy1.^2);


do_apod=1;
if do_apod==1
kz_c11=sqrt((k0*n1)^2-kxx1.^2-kyy1.^2);
apod=1./sqrt(kz_c11/(n1.*k0));
else 
    apod=ones(NN,NN);
end


dz=0.005;
zpos=(-30:30).*dz;
AA=1000; bg=50;

 ddxy=1e-6; % 10nm     0.0001
 ddz=1e-6;  %1nm       0.1nm
x0=0; y0=0;
z=0;

%z1=10; z2=12.2;
z1=0;z2=0;
phaseid1=1; phaseid2=1 ;





for jj=1:length(zpos)

focpos=zpos(jj);
%focpos=0;
fpupil=CTF1.*czt_getphasexyz(kxx1,kyy1,kz_c1,kz_c2,x0,y0,z,focpos);
fmask1=createmask(kxx1,kyy1,phaseid1,k0,na);
fkxky=fpupil.*fmask1.*apod;
im=czt_getcztfft(fkxky,R,L,NN,MM);

fpupil=CTF1.*czt_getphasexyz(kxx1,kyy1,kz_c1,kz_c2,x0,y0,z1,z2-focpos);
fmask1=createmask(kxx1,kyy1,phaseid2,k0,na);
fkxky=fpupil.*fmask1.*apod;
im1=czt_getcztfft(fkxky,R,L,NN,MM);

beadpsf(:,:,jj,1)=Mod1(0,kmax1, n0).*abs(im+im1).^2;
beadpsf(:,:,jj,2)=Mod2(0,kmax1, n0).*abs(im+im1).^2;
beadpsf(:,:,jj,3)=Mod3(0,kmax1, n0).*abs(im+im1).^2;

beadpsf(:,:,jj,4)=Mod1(0,kmax1, n0).*abs(im-im1).^2;
beadpsf(:,:,jj,5)=Mod2(0,kmax1, n0).*abs(im-im1).^2;
beadpsf(:,:,jj,6)=Mod3(0,kmax1, n0).*abs(im-im1).^2;

beadpsf(:,:,jj,7)=Mod1(0,kmax1, n0).*abs(im+j.*im1).^2;
beadpsf(:,:,jj,8)=Mod2(0,kmax1, n0).*abs(im+j.*im1).^2;
beadpsf(:,:,jj,9)=Mod3(0,kmax1, n0).*abs(im+j.*im1).^2;

beadpsf(:,:,jj,10)=Mod1(0,kmax1, n0).*abs(im-j.*im1).^2;
beadpsf(:,:,jj,11)=Mod2(0,kmax1, n0).*abs(im-j.*im1).^2;
beadpsf(:,:,jj,12)=Mod3(0,kmax1, n0).*abs(im-j.*im1).^2;

% 
% figure
% imagesc(abs(im1));
% figure(2)
% imagesc(angle(im1));
% figure(3)
% imagesc(abs(im));
% figure(4)
% imagesc(angle(im));

figure(6)
subplot(221)
imagesc(abs(im+j.*im1).^2);
subplot(222)
imagesc(abs(im-j.*im1).^2);
subplot(223)
imagesc(abs(im-im1).^2);
subplot(224)
imagesc(abs(im+im1).^2);


fpupil=CTF1.*czt_getphasexyz(kxx1,kyy1,kz_c1,kz_c2,x0+ddxy,y0,z,focpos);
fmask1=createmask(kxx1,kyy1,phaseid1,k0,na);
fkxky=fpupil.*fmask1.*apod;
im=czt_getcztfft(fkxky,R,L,NN,MM);

fpupil=CTF1.*czt_getphasexyz(kxx1,kyy1,kz_c1,kz_c2,x0+ddxy,y0,z1,z2-focpos);
fmask1=createmask(kxx1,kyy1,phaseid2,k0,na);
fkxky=fpupil.*fmask1.*apod;
im1=czt_getcztfft(fkxky,R,L,NN,MM);


beadpsfdx(:,:,jj,1)=Mod1(ddxy,kmax1, n0).*abs(im+im1).^2;
beadpsfdx(:,:,jj,2)=Mod2(ddxy,kmax1, n0).*abs(im+im1).^2;
beadpsfdx(:,:,jj,3)=Mod3(ddxy,kmax1, n0).*abs(im+im1).^2;

beadpsfdx(:,:,jj,4)=Mod1(ddxy,kmax1, n0).*abs(im-im1).^2;
beadpsfdx(:,:,jj,5)=Mod2(ddxy,kmax1, n0).*abs(im-im1).^2;
beadpsfdx(:,:,jj,6)=Mod3(ddxy,kmax1, n0).*abs(im-im1).^2;

beadpsfdx(:,:,jj,7)=Mod1(0,kmax1, n0).*abs(im+j.*im1).^2;
beadpsfdx(:,:,jj,8)=Mod2(0,kmax1, n0).*abs(im+j.*im1).^2;
beadpsfdx(:,:,jj,9)=Mod3(0,kmax1, n0).*abs(im+j.*im1).^2;

beadpsfdx(:,:,jj,10)=Mod1(0,kmax1, n0).*abs(im-j.*im1).^2;
beadpsfdx(:,:,jj,11)=Mod2(0,kmax1, n0).*abs(im-j.*im1).^2;
beadpsfdx(:,:,jj,12)=Mod3(0,kmax1, n0).*abs(im-j.*im1).^2;




fpupil=CTF1.*czt_getphasexyz(kxx1,kyy1,kz_c1,kz_c2,x0,y0+ddxy,z,focpos);
fmask1=createmask(kxx1,kyy1,phaseid1,k0,na);
fkxky=fpupil.*fmask1.*apod;
im=czt_getcztfft(fkxky,R,L,NN,MM);

fpupil=CTF1.*czt_getphasexyz(kxx1,kyy1,kz_c1,kz_c2,x0,y0+ddxy,z1,z2-focpos);
fmask1=createmask(kxx1,kyy1,phaseid2,k0,na);
fkxky=fpupil.*fmask1.*apod;
im1=czt_getcztfft(fkxky,R,L,NN,MM);

beadpsfdy(:,:,jj,1)=Mod1(0,kmax1, n0).*abs(im+im1).^2;
beadpsfdy(:,:,jj,2)=Mod2(0,kmax1, n0).*abs(im+im1).^2;
beadpsfdy(:,:,jj,3)=Mod3(0,kmax1, n0).*abs(im+im1).^2;

beadpsfdy(:,:,jj,4)=Mod1(0,kmax1, n0).*abs(im-im1).^2;
beadpsfdy(:,:,jj,5)=Mod2(0,kmax1, n0).*abs(im-im1).^2;
beadpsfdy(:,:,jj,6)=Mod3(0,kmax1, n0).*abs(im-im1).^2;

beadpsfdy(:,:,jj,7)=Mod1(ddxy,kmax1, n0).*abs(im+j.*im1).^2;
beadpsfdy(:,:,jj,8)=Mod2(ddxy,kmax1, n0).*abs(im+j.*im1).^2;
beadpsfdy(:,:,jj,9)=Mod3(ddxy,kmax1, n0).*abs(im+j.*im1).^2;

beadpsfdy(:,:,jj,10)=Mod1(ddxy,kmax1, n0).*abs(im-j.*im1).^2;
beadpsfdy(:,:,jj,11)=Mod2(ddxy,kmax1, n0).*abs(im-j.*im1).^2;
beadpsfdy(:,:,jj,12)=Mod3(ddxy,kmax1, n0).*abs(im-j.*im1).^2;


fpupil=CTF1.*czt_getphasexyz(kxx1,kyy1,kz_c1,kz_c2,x0,y0,z,focpos+ddz);
fmask1=createmask(kxx1,kyy1,phaseid1,k0,na);
fkxky=fpupil.*fmask1.*apod;
im=czt_getcztfft(fkxky,R,L,NN,MM);

fpupil=CTF1.*czt_getphasexyz(kxx1,kyy1,kz_c1,kz_c2,x0,y0,z1,z2-focpos-ddz);
fmask1=createmask(kxx1,kyy1,phaseid2,k0,na);
fkxky=fpupil.*fmask1.*apod;
im1=czt_getcztfft(fkxky,R,L,NN,MM);


beadpsfdz(:,:,jj,1)=Mod1(0,kmax1, n0).*abs(im+im1).^2;
beadpsfdz(:,:,jj,2)=Mod2(0,kmax1, n0).*abs(im+im1).^2;
beadpsfdz(:,:,jj,3)=Mod3(0,kmax1, n0).*abs(im+im1).^2;

beadpsfdz(:,:,jj,4)=Mod1(0,kmax1, n0).*abs(im-im1).^2;
beadpsfdz(:,:,jj,5)=Mod2(0,kmax1, n0).*abs(im-im1).^2;
beadpsfdz(:,:,jj,6)=Mod3(0,kmax1, n0).*abs(im-im1).^2;

beadpsfdz(:,:,jj,7)=Mod1(0,kmax1, n0).*abs(im+j.*im1).^2;
beadpsfdz(:,:,jj,8)=Mod2(0,kmax1, n0).*abs(im+j.*im1).^2;
beadpsfdz(:,:,jj,9)=Mod3(0,kmax1, n0).*abs(im+j.*im1).^2;

beadpsfdz(:,:,jj,10)=Mod1(0,kmax1, n0).*abs(im-j.*im1).^2;
beadpsfdz(:,:,jj,11)=Mod2(0,kmax1, n0).*abs(im-j.*im1).^2;
beadpsfdz(:,:,jj,12)=Mod3(0,kmax1, n0).*abs(im-j.*im1).^2;


end

sumpsf=sum(sum(sum(beadpsf(:,:,:,1:12),1),2),4);
Imidpsf=sumpsf(1,1,31);

 AA=1000; bg=(1e-5)/12;   %1e-5
 
%Imidpsf=1e11;

    beadpsf=AA.*beadpsf./Imidpsf+bg;
    beadpsfdx=AA.*beadpsfdx./Imidpsf+bg;
    beadpsfdy=AA.*beadpsfdy./Imidpsf+bg;
    beadpsfdz=AA.*beadpsfdz./Imidpsf+bg;
  
    vIsum=beadpsf-bg;
    vIsuma=sum(vIsum(:));
    disp(vIsuma);

    ddxy=ddxy*1e3;
    ddz=ddz*1e3;

    du(:,:,:,:,1)=(beadpsfdx-beadpsf)./ddxy;
    du(:,:,:,:,2)=(beadpsfdy-beadpsf)./ddxy;
    du(:,:,:,:,3)=(beadpsfdz-beadpsf)./ddz;  
    

    
    
    TempPsf=(beadpsf-bg)./AA;
    
    for kk=1:length(zpos)
    
    for ii=1:3
        for jj=1:3
            %tempM=(du(:,:,kk,ii).*du(:,:,kk,jj))./beadpsf(:,:,kk);
            tempM=zeros(size(du,1),size(du,2));
            for mm=1:12
            tempM=tempM+1.*(du(:,:,kk,mm,ii).*du(:,:,kk,mm,jj))./(beadpsf(:,:,kk,mm)+0e-10);
            
            end
            tempM1=sum(sum(tempM,1),2);
            M(ii,jj)=tempM1(:);
        end
    end
    
    
    Fi(kk)=M(3,3);
    
    Minv=inv(M);
    
    CRLB(1:3,kk)=diag(Minv);
    
    end

    CRLB=sqrt(CRLB);
    
    figure
    plot(CRLB(1,:),'r');
    hold on
    plot(CRLB(2,:),'r');
    figure
    plot(CRLB(3,:),'g');
end
   % figure
    %plot(Fi)
    
    function out=Mod1(xw,kmax, n0)
       out=(cos(kmax.*xw-4)).^2;
    end
    
    function out=Mod2(xw,kmax, n0)
       out=(cos(kmax.*xw-4+2.*pi/3)).^2;
    end
    
     function out=Mod3(xw,kmax, n0)
       out=(cos(kmax.*xw-4+4.*pi/3)).^2;
    end
    

    
