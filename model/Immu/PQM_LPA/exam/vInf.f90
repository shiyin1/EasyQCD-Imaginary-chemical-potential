subroutine vInf(k_UV,Vinfi)
!calculate the contribution to thermaldynamical potential arising from
!momenta above UV cutoff

  implicit none
  real(16) k_UV,Vinfi
  real(16) pi
  parameter(pi=3.14159265358979323846264338327950288419716939937510Q+00)
  real(16) T,theta
  real(16) l_com,lphi_com
  real(16) l,lphi,l_con,lphi_con
  integer:: npoint, in
  parameter(npoint=256)
  real(16) w(npoint),y(npoint) !Guass integral
  real(16) k,k_infi
  real(16) Nc,Nf
  parameter(Nc=3.Q+00,Nf=2.Q+00)
  real(16) v3
  parameter(v3=1.Q+00/(2.Q+00*pi**2))
  real(16) Fnf0,Fnf1,Fnf2
  external Fnf0,Fnf1,Fnf2
  real(16) nfall,nfd0x,nfd1x,nfd2x,nfd3x,nfd4x,nfd5x
  real(16) xf,over

  common /Ttheta/ T,theta
  common /polyakov_com/ l_com,lphi_com


  l=l_com
  lphi=lphi_com

  l_con=l
  lphi_con=lphi

  k_infi=k_UV*10.Q+00

  call gauleg(k_UV, k_infi, y, w, npoint)

  Vinfi=0.Q+00
  do in=1, npoint
    k=y(in)

    l=l_con
    lphi=lphi_con

    over=k/T
    if(over > 200.Q+00)then
      nfall=0.Q+00
    else
    nfall=(2*(1 + 3*Exp(2*k/T)*(2 + Exp(2*k/T))*l**2 +                         &
        Exp(3*k/T)*Cos(3*theta) +                                              &
        Exp(k/T)*l*(2*Exp(k/T)*(2 + Exp(2*k/T))*Cos(lphi - 2*theta) +          &
           9*Exp(2*k/T)*l*Cos(2*lphi - theta) +                                &
           (5 + Exp(4*k/T))*Cos(lphi + theta))))/                              &
    (1 + Exp(6*k/T) + 9*Exp(2*k/T)*(1 + Exp(2*k/T))*l**2 +                     &
      2*Exp(3*k/T)*Cos(3*theta) +                                              &
      6*Exp(k/T)*l*((Exp(k/T) + Exp(3*k/T))*Cos(lphi - 2*theta) +              &
         3*Exp(2*k/T)*l*Cos(2*lphi - theta) +                                  &
         (1 + Exp(4*k/T))*Cos(lphi + theta)))
    end if
      Vinfi=Vinfi+w(in)*k**3*(0.Q+00-nfall)
  end do
  Vinfi=Vinfi*v3*4*Nc*Nf/3.Q+00/2.Q+00
end
