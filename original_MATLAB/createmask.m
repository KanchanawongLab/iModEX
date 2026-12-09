function fmask = createmask(kxx,kyy,maskmode,k0,na)

NN1=size(kxx,1);
NN2=size(kxx,2);


fai=atan2(kxx,kyy);
switch maskmode
    case 1
      fmask=ones(NN1,NN2);
      
      
    case 2
        fmask=zeros(NN1,NN2);
       num_pupil=2;
 %   theta_pupil=linspace(0,2*k0*na,num_pupil+1);  % seems that direct
%       is worse
          theta_pupil=linspace(1,cos(asin(na/1.52)),num_pupil+1);
        theta_pupil=k0*1.52*sin(acos(theta_pupil));
       theta_pupil=2.*theta_pupil;
      for l=1:num_pupil
       fmask=fmask+exp(j.*(2.*(1)).*fai).*((-1)^(l+1)).*(circ(kxx,kyy,theta_pupil(l+1))-circ(kxx,kyy,theta_pupil(l)));
       %fmask=fmask+(2.*(l-1)).*fai.*((1)^(l+1)).*(circ(kxx,kyy,theta_pupil(l+1))-circ(kxx,kyy,theta_pupil(l)));
        %fpupil=fpupil+exp(j.*1.*(2.*l).*fai).*(1)^(l+1).*(circ(kxx,kyy,theta_pupil(l+1))-circ(kxx,kyy,theta_pupil(l)));
      end
      fmask=exp(j.*fmask);
      
    case 3
        fmask=exp(j.*1.*fai);
 
   
    case 4
        
       fmask=zeros(NN1,NN2);
       num_pupil=4;
       theta_pupil=[0,1.33,na];
       theta_pupil=k0*theta_pupil;
       theta_pupil=2.*theta_pupil;
       dxx0=1; %around one pixel
       for l=2
       fmask=exp(j.*0.*(l-1).*fai).*(circ(kxx,kyy,theta_pupil(l+1))-circ(kxx,kyy,theta_pupil(l)));
       end
       
       fmask=(circ(kxx,kyy,theta_pupil(2))-circ(kxx,kyy,theta_pupil(1))).*exp(j.*2*(kxx.^2-kyy.^2)./200)+fmask;
       
       % fmask=(randi(2,NN1)-1).*exp(j.*kxx.*dxx0);
     
    case 5 
        fmask=exp(-j.*1.*(fai));
        
    case 6
        fmask=exp(j.*10e-3*(kxx.^2-kyy.^2));
     
    case 7 
        fmask=exp(j.*10e-3*(-kxx.^2+kyy.^2));
        
    case 8
        fmask=angle(1+exp(j.*kxx.*1));
        fmask=exp(j.*fmask);
        
    case 9
        fmask=1.*(fai>0);
        fmask=exp(j.*pi.*fmask);
        
    case 10
        fmask=1.*(fai>0);
        fmask=exp(-j.*pi/4.*fmask);
        
    %0-pi phase mask
    case 11
        idk=(kxx>0);
        fmask=ones(NN1,NN2);
        fmask(idk)=exp(j.*pi);
%         figure
%         imagesc(angle(fmask));
     case 12
        fmask=zeros(NN1,NN2);
       num_pupil=2;
       theta_pupil=[0,  0.9/1.52, na/1.52];   % originally 0.9
         
       theta_pupil=k0*1.52.*theta_pupil;
       theta_pupil=2.*theta_pupil;
       dfai=[0,pi];
      for l=1:num_pupil
       fmask=fmask+exp(j.*dfai(l)).*(circ(kxx,kyy,theta_pupil(l+1))-circ(kxx,kyy,theta_pupil(l)));
       
      end
      
%       figure
%        imagesc(angle(fmask))
    
    % 4pi minflux psf
    case 13
         alfa=0.4;  % bigger than one, means bigger pupil, less shift
         theta_pupil=alfa*k0*na/2;
         theta_pupil2=k0*na-theta_pupil;
         anglek=[0,120,240].*pi/180;
         for kk=1:3
         shiftkx=theta_pupil2.*cos(anglek(kk));
         shiftky=theta_pupil2.*sin(anglek(kk));
         fmask1=circ(kxx-shiftkx,kyy-shiftky,2*theta_pupil);
         fmask2=circ(kxx+shiftkx,kyy+shiftky,2*theta_pupil);
         fmask(:,:,2*kk-1)=fmask1;
         fmask(:,:,kk*2)=fmask2;
%          figure
%          imagesc(fmask1)
%          figure
%          imagesc(fmask2)
         end
         
    case 14
        n0=1.52;
        fpupil=0.*circ(kxx,kyy,2*k0*na);
       num_pupil=3;
       theta_pupil=linspace(0,2*k0*na,num_pupil+1);
       theta_pupil=linspace(1,cos(asin(na/1.52)),num_pupil+1);
       theta_pupil=2*k0*n0*sin(acos(theta_pupil));
       for l=1:num_pupil
            fpupil=fpupil+exp(j.*1.*(2.*l).*fai).*(1)^(l+1).*(circ(kxx,kyy,theta_pupil(l+1))-circ(kxx,kyy,theta_pupil(l)));
       end
        
       fmask=  fpupil;
         
       case 15
        n0=1.52;
        fpupil=0.*circ(kxx,kyy,2*k0*na);
       num_pupil=2;
       theta_pupil=linspace(0,2*k0*na,num_pupil+1);
       theta_pupil=linspace(1,cos(asin(na/1.52)),num_pupil+1);
       theta_pupil=2*k0*n0*sin(acos(theta_pupil));
       for l=1:num_pupil
            fpupil=fpupil+exp(j.*1.*(2.*l-3).*fai).*(1)^(l+1).*(circ(kxx,kyy,theta_pupil(l+1))-circ(kxx,kyy,theta_pupil(l)));
       end
        
       fmask=  fpupil; 
       
         case 16
        n0=1.52;
        fpupil=0.*circ(kxx,kyy,2*k0*na);
       num_pupil=2;
       theta_pupil=linspace(0,2*k0*na,num_pupil+1);
       theta_pupil=linspace(1,cos(asin(na/1.52)),num_pupil+1);
       theta_pupil=2*k0*n0*sin(acos(theta_pupil));
       for l=1:num_pupil
            fpupil=fpupil+exp(-j.*1.*(2.*l-3).*fai).*(1)^(l+1).*(circ(kxx,kyy,theta_pupil(l+1))-circ(kxx,kyy,theta_pupil(l)));
       end
        
       fmask=  fpupil; 
       
       % 4pi minflux psf
    case 17
         alfa=0.9;  % bigger than one, means bigger pupil, less shift
         theta_pupil=alfa*k0*na/2;
         theta_pupil2=k0*na-theta_pupil;
         anglek=0;
        
         shiftkx=theta_pupil2;
         shiftky=0;
         fmask1=circ(kxx-shiftkx,kyy-shiftky,2*theta_pupil);
         fmask2=circ(kxx+shiftkx,kyy-shiftky,2*theta_pupil);
         fmask=fmask1-fmask2;
      
%           figure
%           imagesc(fmask)
   
   %bessel beams
   case 18
        fmask=zeros(NN1,NN2);
       num_pupil=2;
       theta_pupil=[0.4/1.52, na/1.52];   %original 0.9
       
       
       theta_pupil=k0*1.52.*theta_pupil;
       theta_pupil=2.*theta_pupil;
       dfai=[0,pi]; amp=[1, 0.43];
       for l=1:num_pupil
       fmask=fmask+amp(l).*exp(j.*dfai(l)).*(circ(kxx,kyy,theta_pupil(l))-circ(kxx,kyy,-0.1+theta_pupil(l)));
       
      end
      




   end
      
       
end 








%  theta_pupil=[theta_pupil,asin(na/n0)];
% theta_pupil=2*k0*n0*sin(theta_pupil);

% for l=1:num_pupil
%     fkxky=fkxky+exp(-j.*0.*fai).*exp(j.*2.*l.*fai).*(1)^(l+1).*(circ(kxx,kyy,theta_pupil(l+1))-circ(kxx,kyy,theta_pupil(l)));
% end


% the double helix used in sci rep paper
%  fpupil=0.*circ(kxx,kyy,2*k0*na);
%  num_pupil=3;
% theta_pupil=linspace(0,2*k0*na,num_pupil+1);
% theta_pupil=linspace(1,cos(asin(na/n0)),num_pupil+1);
% theta_pupil=2*k0*n0*sin(acos(theta_pupil));
% for l=1:num_pupil
%     fpupil=fpupil+exp(j.*1.*(2.*l).*fai).*(1)^(l+1).*(circ(kxx,kyy,theta_pupil(l+1))-circ(kxx,kyy,theta_pupil(l)));
% end