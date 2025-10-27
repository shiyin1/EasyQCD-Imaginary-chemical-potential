subroutine dtVdiff1(kk,yflowk,rhok,l,phi,dtVd1l,dtVd1lphi)
!This subroutine calculate various differential kernal corresponding 0<k<k_UV

  implicit none

  real(16) kk,yflowk(50),rhok
  real(16) l,phi
  real(16) k,h,etaphi,etapsi,rho
  real(16) mf2
  real(16) T,theta
  real(16) xf,over,a
  real(16) zb,zf !distinguish the transverse and longituidanl wave function renormalization
  real(16) Nc,Nf
  parameter(Nc=3.Q+00,Nf=2.Q+00)
  real(16) pi
  parameter(pi=3.14159265358979323846264338327950288419716939937510Q+00)
  real(16) v3
  parameter(v3=1./(2.Q+00*pi**2))
  real(16) nfdl,nfdphi
  real(16) dtVd1l,dtVd1lphi

  common /Ttheta/ T,theta

  k=kk
  h=yflowk(9)

  etaphi=yflowk(14)
  etapsi=yflowk(15)
 
  rho=rhok

  zb=1.Q+00
  zf=1.Q+00

  mf2=(h**2*rho)/2.Q+00

  xf=Sqrt(k**2+ mf2)/zf

  over=xf/T
  if(over > 60.Q+00)then
  nfdl=0.Q+00
  nfdphi=0.Q+00

  else
  a=Exp(over)  
  nfdl=(2*(6*a**2*(2 + a**2)*l + 9*a**3*l*Cos(2*phi - theta) +                  &
         a*(2*a*(2 + a**2)*Cos(phi - 2*theta) +                                 &
            9*a**2*l*Cos(2*phi - theta) + (5 + a**4)*Cos(phi + theta))))/       &
     (1 + a**6 + 9*a**2*(1 + a**2)*l**2 + 2*a**3*Cos(3*theta) +                 &
       6*a*l*((a + a**3)*Cos(phi - 2*theta) +                                   &
          3*a**2*l*Cos(2*phi - theta) + (1 + a**4)*Cos(phi + theta))) -         &
    (2*(18*a**2*(1 + a**2)*l + 18*a**3*l*Cos(2*phi - theta) +                   &
         6*a*((a + a**3)*Cos(phi - 2*theta) +                                   &
            3*a**2*l*Cos(2*phi - theta) + (1 + a**4)*Cos(phi + theta)))*        &
       (1 + 3*a**2*(2 + a**2)*l**2 + a**3*Cos(3*theta) +                        &
         a*l*(2*a*(2 + a**2)*Cos(phi - 2*theta) +                               &
            9*a**2*l*Cos(2*phi - theta) + (5 + a**4)*Cos(phi + theta))))/       &
     (1 + a**6 + 9*a**2*(1 + a**2)*l**2 + 2*a**3*Cos(3*theta) +                 &
        6*a*l*((a + a**3)*Cos(phi - 2*theta) +                                  &
           3*a**2*l*Cos(2*phi - theta) + (1 + a**4)*Cos(phi + theta)))**2

  nfdphi=(-12*a*l*(1 + 3*a**2*(2 + a**2)*l**2 + a**3*Cos(3*theta) +             &
         a*l*(2*a*(2 + a**2)*Cos(phi - 2*theta) +                               &
            9*a**2*l*Cos(2*phi - theta) + (5 + a**4)*Cos(phi + theta)))*        &
       (-((a + a**3)*Sin(phi - 2*theta)) - 6*a**2*l*Sin(2*phi - theta) -        &
         (1 + a**4)*Sin(phi + theta)))/                                         &
     (1 + a**6 + 9*a**2*(1 + a**2)*l**2 + 2*a**3*Cos(3*theta) +                 &
        6*a*l*((a + a**3)*Cos(phi - 2*theta) +                                  &
           3*a**2*l*Cos(2*phi - theta) + (1 + a**4)*Cos(phi + theta)))**2 +     &
    (2*a*l*(-2*a*(2 + a**2)*Sin(phi - 2*theta) -                                &
         18*a**2*l*Sin(2*phi - theta) - (5 + a**4)*Sin(phi + theta)))/          &
     (1 + a**6 + 9*a**2*(1 + a**2)*l**2 + 2*a**3*Cos(3*theta) +                 &
       6*a*l*((a + a**3)*Cos(phi - 2*theta) + 3*a**2*l*Cos(2*phi - theta) +     &
          (1 + a**4)*Cos(phi + theta)))              
  end if                           
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  
  dtVd1l=(-2*(1 - etapsi/4.Q+00)*k**5*Nc*Nf*(-nfdl)*v3)/(3.Q+00*Sqrt(k**2 + mf2)*zf)
  dtVd1lphi=(-2*(1 - etapsi/4.Q+00)*k**5*Nc*Nf*(-nfdphi)*v3)/(3.Q+00*Sqrt(k**2 + mf2)*zf)
end
