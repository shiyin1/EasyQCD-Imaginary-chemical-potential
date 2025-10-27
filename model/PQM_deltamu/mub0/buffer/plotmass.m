clear;
mf=load('mf.dat');
mp=load('mPion.dat');
ms=load('mSigma.dat');
fpi=load('fpi.dat');
T=load('TMeV.dat');
%dmf=(mf(1:248)-mf(3:250))/2.;
plot(T,mf);
hold on;
plot(T,mp);
plot(T,ms);
figure
plot(T,fpi);
%figure;
%plot(dmf)