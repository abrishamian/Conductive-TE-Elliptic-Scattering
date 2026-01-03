       % matlab file for your plot ( remove c and use it in matlab)
       close all
       clear all
       load s1.p;
       load s2.p
       load s3.p
       plot(s1(:,1),s1(:,2),'b','linewidth',3);
       hold;
       plot(s2(:,1),s2(:,2),'r*','linewidth',2);
       plot(s3(:,1),s3(:,2),'g-.','linewidth',2);
       axis tight
       title(' Scattering TE wave by a Conducting Elliptic Cylinder')
       xlabel('\Phi angle')
       ylabel('\sigma/\lambda')
       gtext('\phi_0=90^o;   f=1[GHz]')
       gtext('A=\lambda;  B=\lambda/4') 
       legend('Series', 'MoM','PO',2)
       pause(5)       
      % print -depsc2 -r200 ellips.eps
       print -djpeg -r200 EMTE.jpg
       close all
