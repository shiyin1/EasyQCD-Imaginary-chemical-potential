clear
T=(10:300)';
deltamuB=3./T;
for i=1:1
    muB=3*pi*i/8;
    a=['./Tem1/buffer/Vtotal.dat'];
    b=['./Tem2/buffer/Vtotal.dat'];
    c=['./Tem3/buffer/Vtotal.dat'];
    Va=load(a);
    Pa=(Va(1)-Va)./T.^4;
    Vb=load(b);
    Pb=(Vb(1)-Vb)./T.^4;
    Vc=load(c);
    Pc=(Vc(1)-Vc)./T.^4;
    chi2(:,i)=abs((Pc-2*Pb+Pa)./deltamuB.^2./T.^2);
end
plot(T,chi2(:,1),'r')