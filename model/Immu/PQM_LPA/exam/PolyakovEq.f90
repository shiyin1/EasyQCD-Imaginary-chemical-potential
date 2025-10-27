subroutine PolyakovEq(n, x, fvec)

  implicit none

  integer n
  real(16) x(n), fvec(n)                     !x(2)
  real(16) l,lphi
  integer i,j
  integer npoint1, ii
  parameter(npoint1=256)
  real(16) w1(npoint1),y1(npoint1) !Guass integral
  integer npoint2
  parameter(npoint2=256)
  real(16) w2(npoint2),y2(npoint2) !Guass integral
  real(16) kA(npoint1),yflowA(npoint1,50)
  real(16) kk,yflowk(50),Zphik,Zpsik,rhok
  real(16) rho0k0,Zphik0
  real(16) rho0
  real(16) pi
  parameter(pi=3.14159265358979323846264338327950288419716939937510Q+00)
  real(16) dtVd1l,dtVd1lphi
  real(16) Vd1l_1,Vd1lphi_1,Vd1l_2,Vd1lphi_2,Vd1l_4,Vd1lphi_4,Vd1l,Vd1lphi
  real(16) T,theta
  real(16) a1,a2,a3,a4,a5,b1,b2,b3,b4,c1,c2,c3,c4,c5,d1,d2,d3,d4,d5,T0,T_r,aPolya,cPolya,dPolya,bPolya

  common /y1w1/ y1, w1
  common /y2w2/ y2, w2
  common /flowconfi/ kA,yflowA
  common /rho0Zphi/ rho0k0,Zphik0
  common /Ttheta/ T,theta

  l=x(1)
  lphi=x(2)

  Vd1l_1=0.Q+00
  Vd1lphi_1=0.Q+00
  do ii=1, npoint1
    kk=kA(ii)
    yflowk=yflowA(ii,:)
    Zphik=yflowA(ii,10)
    Zpsik=yflowA(ii,11)
    rhok=rho0k0*Zphik/Zphik0
    call dtVdiff1(kk,yflowk,rhok,l,lphi,dtVd1l,dtVd1lphi)
    Vd1l_1=Vd1l_1+w1(ii)/kk*dtVd1l
    Vd1lphi_1=Vd1lphi_1+w1(ii)/kk*dtVd1lphi
  end do
  Vd1l_2=0.Q+00
  Vd1lphi_2=0.Q+00
  do ii=1, npoint2
    kk=y2(ii)
    call dtVdiff2(kk,l,lphi,dtVd1l,dtVd1lphi)
    Vd1l_2=Vd1l_2-w2(ii)/kk*dtVd1l
    Vd1lphi_2=Vd1lphi_2-w2(ii)/kk*dtVd1lphi
  end do
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!glue potential
  a1=-44.14Q+00
  a2=151.4Q+00
  a3=-90.0677Q+00
  a4=2.77173Q+00
  a5=3.56403Q+00

  b1=-0.32665Q+00
  b2=-82.9823Q+00
  b3=3.Q+00
  b4=5.85559Q+00

  c1=-50.7961Q+00
  c2=114.038Q+00
  c3=-89.4596Q+00
  c4=3.08718Q+00
  c5=6.72812Q+00

  d1=27.0885Q+00
  d2=-56.0859Q+00
  d3=71.2225Q+00
  d4=2.9715Q+00
  d5=6.61433Q+00

  T0=265.Q+00

  T_r=0.75Q+00*(T-T0)/T0+1.Q+00

  aPolya=(a1+a2/T_r+a3/T_r**2)/(1.Q+00+a4/T_r+a5/T_r**2)
  cPolya=(c1+c2/T_r+c3/T_r**2)/(1.Q+00+c4/T_r+c5/T_r**2)
  dPolya=(d1+d2/T_r+d3/T_r**2)/(1.Q+00+d4/T_r+d5/T_r**2)

  bPolya=b1*T_r**(-b4)*(1.Q+00-exp(b2/T_r**b3))

  Vd1l_4=l*T**4*(-aPolya + 4*dPolya*l**2 + 3*cPolya*l*Cos(3*lphi) +            &
      (12*bPolya*(1 + l**2 - 2*l*Cos(3*lphi)))/                                &
       (-1 + 6*l**2 + 3*l**4 - 8*l**3*Cos(3*lphi)))

  Vd1lphi_4=3*l**3*T**4*(-cPolya +                                             &
      (8*bPolya)/(-1 + 6*l**2 + 3*l**4 - 8*l**3*Cos(3*lphi)))*Sin(3*lphi)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  Vd1l=Vd1l_1+Vd1l_2+Vd1l_4
  Vd1lphi=Vd1lphi_1+Vd1lphi_2+Vd1lphi_4
  fvec(1)=Vd1l
  fvec(2)=Vd1lphi
end
