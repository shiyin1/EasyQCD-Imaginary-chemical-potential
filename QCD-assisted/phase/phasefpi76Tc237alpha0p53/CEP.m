clear
%mfall=load('mf.dat');
%mf=reshape(mfall,300,68);
T=(1:250)';
l=53;
for i=1:l
    filename=['Tem',num2str(i),'/buffer/mf.dat'];
    mf(:,i)=load(filename);
    mu(i)=12*(i-1);
end
dmfdT=(mf(2:end,:)-mf(1:end-1,:))/2.;
T_mid=(T(1:end-1)+T(2:end))/2;
for i=1:l
    dmfdTmin(i)=min(dmfdT(:,i));
    Tminnum(i)=find(dmfdT(:,i)==dmfdTmin(i));
    T_hi=T_mid(Tminnum(i)-5):0.0001:T_mid(Tminnum(i)+5);
    pol=polyfit(T_mid(Tminnum(i)-5:Tminnum(i)+5),dmfdT(Tminnum(i)-5:Tminnum(i)+5,i),3);
    dmfdT_hi=polyval(pol,T_hi);
    mindmfdT=min(dmfdT_hi);
    mindmfdt08=0.8*mindmfdT;
    Tmin(i)=min(T_hi(dmfdT_hi==mindmfdT));
    Tlow=T_mid(find(T_mid<Tmin(i)));
    dmfdT_low=dmfdT(find(T_mid<Tmin(i)),i);
    Thig=T_mid(find(T_mid>Tmin(i)));
    dmfdT_hig=dmfdT(find(T_mid>Tmin(i)),i);
    Tmindown(i)=min(Tlow(find(dmfdT_low<mindmfdt08)));
    T_down_hi=T_mid(Tmindown(i)-2.5):0.0001:T_mid(Tmindown(i)+2.5);
    pol2=polyfit(T_mid(Tmindown(i)-2.5:Tmindown(i)+2.5),dmfdT(Tmindown(i)-2.5:Tmindown(i)+2.5,i),3);
    dmfdT_hi_down=polyval(pol2,T_down_hi);
    Tmindown(i)=min(T_down_hi(find(dmfdT_hi_down<mindmfdt08)));
    Tminup(i)=max(Thig(find(dmfdT_hig<mindmfdt08)));
    T_up_hi=T_mid(Tminup(i)-2.5):0.0001:T_mid(Tminup(i)+2.5);
    pol3=polyfit(T_mid(Tminup(i)-2.5:Tminup(i)+2.5),dmfdT(Tminup(i)-2.5:Tminup(i)+2.5,i),3);
    dmfdT_hi_up=polyval(pol3,T_up_hi);
    Tminup(i)=max(T_up_hi(find(dmfdT_hi_up<mindmfdt08)));
    
    figure(1)
    plot(T_mid,dmfdT(:,i),'b')
    hold on
    plot(T_hi,dmfdT_hi,'r')
    plot(T_mid,mindmfdt08*ones(size(T_mid)),'k')
    plot(T_down_hi,dmfdT_hi_down,'c')
    plot(T_up_hi,dmfdT_hi_up,'c')
    hold off
end
muB=12*(1:1:l);
pol4=polyfit(muB.^2,Tmin,2);
pol5=polyfit(muB.^2,Tmindown,2);
pol6=polyfit(muB.^2,Tminup,2);
muB_hi=0:0.1:850;
Tc_fit=polyval(pol4,muB_hi.^2);
Tc_fit_down=polyval(pol5,muB_hi.^2);
Tc_fit_up=polyval(pol6,muB_hi.^2);

figure(2)
plot(muB,Tmin,'ro')
hold on
plot(muB,Tmindown,'bo')
plot(muB,Tminup,'go')
plot(muB_hi,Tc_fit,'r-')
plot(muB_hi,Tc_fit_down,'b-')
plot(muB_hi,Tc_fit_up,'g-')
hold off