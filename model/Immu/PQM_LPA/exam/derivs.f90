subroutine derivs(x,y,dydx)
!Calculating the right hand side of differential equations

  implicit none

  real(16) pi
  parameter(pi=3.14159265358979323846264338327950288419716939937510Q+00)
  integer NMAX
  !maximal number of differential equations
  parameter(NMAX=50)
  real(16) x,y(NMAX),dydx(NMAX)
  integer N_str(4)
  !store the structure of functions of ODE
  integer Nv,Nh,Nz,Nck
  real(16) k
  !IR cutoff in flow equations
  real(16) lam0,lam1,lam2,lam3,lam4,lam5,lam6,lam7
  real(16) h
  real(16) Zphi,Zpsi
  real(16) c,kappa
  real(16) etaphi,etapsi
  !meson and quark anomanous dimension
  real(16) Nc
  parameter(Nc=3.Q+00)
  real(16) rho
  !phi_a**2/2
  real(16) T,theta
  real(16) k_UV,k_IR,t_UV,t_IR
  real(16) mb2d0rho(2),mb2d1rho(2),mb2d2rho(2),mb2d3rho(2),mb2d4rho(2),mb2d5rho(2)
  real(16) mf2d0rho,mf2d1rho
  real(16) nb(2),nbd0x(2),nbd1x(2),nbd2x(2),nbd3x(2),nbd4x(2),nbd5x(2)
  real(16) nfalld0x,nfalld1x,nfalld2x,nfalld3x,nfalld4x,nfalld5x
  real(16) lbt0(2),lbt1(2),lbt2(2),lbt3(2),lbt4(2),lbt5(2)
  real(16) lft0,lft1,lft2,lft3,lft4,lft5
  real(16) dr0dtV,dr1dtV,dr2dtV,dr3dtV,dr4dtV,dr5dtV
  real(16) dlam0dt,dlam1dt,dlam2dt,dlam3dt,dlam4dt,dlam5dt,dlam6dt,dlam7dt
  real(16) dZphidt,dZpsidt,dcdt,dkappadt,dhdt
  real(16) l_com,lphi_com
  real(16) l,lphi
  !polyakov loop
  real(16) k44pi2
  !calculate accelerate,no sence

  common /strucFun/ N_str
  common /Ttheta/ T,theta
  common /kRange/k_UV,k_IR,t_UV,t_IR
  common /polyakov_com/ l_com,lphi_com

  Nv=N_str(1)
  Nh=N_str(2)
  Nz=N_str(3)
  Nck=N_str(4)

  k=k_UV*exp(x)
  lam1=y(1)
  lam2=y(2)
  lam3=y(3)
  lam4=y(4)
  lam5=y(5)
  lam6=y(6)
  lam7=y(7)
  lam0=y(Nv+1)
  h=y((Nv+1)+1)
  Zphi=y((Nv+1)+(Nh+1)+1)
  Zpsi=y((Nv+1)+(Nh+1)+2)
  c=y((Nv+1)+(Nh+1)+Nz+1)
  kappa=y((Nv+1)+(Nh+1)+Nz+2)

  rho=kappa
  !calculations are performed at expansion point kappa
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!mass and their derivatives
  mb2d0rho(1)=lam1
  mb2d1rho(1)=lam2
  mb2d2rho(1)=lam3
  mb2d3rho(1)=lam4
  mb2d4rho(1)=lam5
  mb2d5rho(1)=lam6

  mb2d0rho(2)=lam1 + 2*lam2*rho
  mb2d1rho(2)=3*lam2 + 2*lam3*rho
  mb2d2rho(2)=5*lam3 + 2*lam4*rho
  mb2d3rho(2)=7*lam4 + 2*lam5*rho
  mb2d4rho(2)=9*lam5 + 2*lam6*rho
  mb2d5rho(2)=11*lam6 + 2*lam7*rho

  mf2d0rho=(h**2*rho)/2.Q+00
  mf2d1rho=h**2/2.Q+00

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  call Fnb(Sqrt(k**2 + mb2d0rho),T,nb)
  call nbdx(nb,nbd0x,nbd1x,nbd2x,nbd3x,nbd4x,nbd5x)

  l=l_com
  lphi=lphi_com

  call nfdx(l,lphi,Sqrt(k**2 + mf2d0rho),nfalld0x,nfalld1x,nfalld2x,nfalld3x,nfalld4x,nfalld5x)

  etaphi=0.Q+00
  etapsi=0.Q+00

  lbt0=(2*(1 - etaphi/5.Q+00)*k*(0.5Q+00 + nbd0x))/(3.Q+00*Sqrt(k**2 + mb2d0rho))

  lbt1=-((1 - etaphi/5.Q+00)*k*mb2d1rho*(0.5Q+00 + nbd0x))/                             &
     (3.Q+00*(k**2 + mb2d0rho)**1.5) +                                          &
    ((1 - etaphi/5.Q+00)*k*mb2d1rho*nbd1x)/(3.Q+00*(k**2 + mb2d0rho))

  lbt2=((1 - etaphi/5.Q+00)*k*mb2d1rho**2*(0.5Q+00 + nbd0x))/                           &
     (2.Q+00*(k**2 + mb2d0rho)**2.5) -                                              &
    ((1 - etaphi/5.Q+00)*k*mb2d2rho*(0.5Q+00 + nbd0x))/                                 &
     (3.Q+00*(k**2 + mb2d0rho)**1.5) -                                              &
    ((1 - etaphi/5.Q+00)*k*mb2d1rho**2*nbd1x)/(2.Q+00*(k**2 + mb2d0rho)**2) +           &
    ((1 - etaphi/5.Q+00)*k*mb2d2rho*nbd1x)/(3.Q+00*(k**2 + mb2d0rho)) +                 &
    ((1 - etaphi/5.Q+00)*k*mb2d1rho**2*nbd2x)/(6.Q+00*(k**2 + mb2d0rho)**1.5)

  lbt3=(-5*(1 - etaphi/5.Q+00)*k*mb2d1rho**3*(0.5Q+00 + nbd0x))/                        &
     (4.Q+00*(k**2 + mb2d0rho)**3.5Q+00) +                                              &
    (3*(1 - etaphi/5.Q+00)*k*mb2d1rho*mb2d2rho*(0.5Q+00 + nbd0x))/                      &
     (2.Q+00*(k**2 + mb2d0rho)**2.5) -                                              &
    ((1 - etaphi/5.Q+00)*k*mb2d3rho*(0.5Q+00 + nbd0x))/                                 &
     (3.Q+00*(k**2 + mb2d0rho)**1.5) +                                              &
    (5*(1 - etaphi/5.Q+00)*k*mb2d1rho**3*nbd1x)/(4.Q+00*(k**2 + mb2d0rho)**3) -         &
    (3*(1 - etaphi/5.Q+00)*k*mb2d1rho*mb2d2rho*nbd1x)/                              &
     (2.Q+00*(k**2 + mb2d0rho)**2) +                                                &
    ((1 - etaphi/5.Q+00)*k*mb2d3rho*nbd1x)/(3.Q+00*(k**2 + mb2d0rho)) -                 &
    ((1 - etaphi/5.Q+00)*k*mb2d1rho**3*nbd2x)/(2.Q+00*(k**2 + mb2d0rho)**2.5) +         &
    ((1 - etaphi/5.Q+00)*k*mb2d1rho*mb2d2rho*nbd2x)/                                &
     (2.Q+00*(k**2 + mb2d0rho)**1.5) +                                              &
    ((1 - etaphi/5.Q+00)*k*mb2d1rho**3*nbd3x)/(12.Q+00*(k**2 + mb2d0rho)**2)

  lbt4=(35*(1 - etaphi/5.Q+00)*k*mb2d1rho**4*(0.5Q+00 + nbd0x))/                        &
     (8.Q+00*(k**2 + mb2d0rho)**4.5) -                                              &
    (15*(1 - etaphi/5.Q+00)*k*mb2d1rho**2*mb2d2rho*(0.5Q+00 + nbd0x))/                  &
     (2.Q+00*(k**2 + mb2d0rho)**3.5) +                                              &
    (3*(1 - etaphi/5.Q+00)*k*mb2d2rho**2*(0.5Q+00 + nbd0x))/                            &
     (2.Q+00*(k**2 + mb2d0rho)**2.5) +                                              &
    (2*(1 - etaphi/5.Q+00)*k*mb2d1rho*mb2d3rho*(0.5 + nbd0x))/                      &
     (k**2 + mb2d0rho)**2.5 - ((1 - etaphi/5.Q+00)*k*mb2d4rho*(0.5Q+00 + nbd0x))/       &
     (3.Q+00*(k**2 + mb2d0rho)**1.5) -                                              &
    (35*(1 - etaphi/5.Q+00)*k*mb2d1rho**4*nbd1x)/(8.Q+00*(k**2 + mb2d0rho)**4) +        &
    (15*(1 - etaphi/5.Q+00)*k*mb2d1rho**2*mb2d2rho*nbd1x)/                          &
     (2.Q+00*(k**2 + mb2d0rho)**3) -                                                &
    (3*(1 - etaphi/5.Q+00)*k*mb2d2rho**2*nbd1x)/(2.Q+00*(k**2 + mb2d0rho)**2) -         &
    (2*(1 - etaphi/5.Q+00)*k*mb2d1rho*mb2d3rho*nbd1x)/(k**2 + mb2d0rho)**2 +        &
    ((1 - etaphi/5.Q+00)*k*mb2d4rho*nbd1x)/(3.Q+00*(k**2 + mb2d0rho)) +                 &
    (15*(1 - etaphi/5.Q+00)*k*mb2d1rho**4*nbd2x)/(8.Q+00*(k**2 + mb2d0rho)**3.5) -      &
    (3*(1 - etaphi/5.Q+00)*k*mb2d1rho**2*mb2d2rho*nbd2x)/                           &
     (k**2 + mb2d0rho)**2.5 + ((1 - etaphi/5.Q+00)*k*mb2d2rho**2*nbd2x)/            &
     (2.Q+00*(k**2 + mb2d0rho)**1.5) +                                              &
    (2*(1 - etaphi/5.Q+00)*k*mb2d1rho*mb2d3rho*nbd2x)/                              &
     (3.Q+00*(k**2 + mb2d0rho)**1.5) -                                              &
    (5*(1 - etaphi/5.Q+00)*k*mb2d1rho**4*nbd3x)/(12.Q+00*(k**2 + mb2d0rho)**3) +        &
    ((1 - etaphi/5.Q+00)*k*mb2d1rho**2*mb2d2rho*nbd3x)/                             &
     (2.Q+00*(k**2 + mb2d0rho)**2) +                                                &
    ((1 - etaphi/5.Q+00)*k*mb2d1rho**4*nbd4x)/(24.Q+00*(k**2 + mb2d0rho)**2.5)

  lbt5=(-315*(1 - etaphi/5.Q+00)*k*mb2d1rho**5*(0.5Q+00 + nbd0x))/                      &
     (16.Q+00*(k**2 + mb2d0rho)**5.5) +                                             &
    (175*(1 - etaphi/5.Q+00)*k*mb2d1rho**3*mb2d2rho*(0.5Q+00 + nbd0x))/                 &
     (4.Q+00*(k**2 + mb2d0rho)**4.5) -                                              &
    (75*(1 - etaphi/5.Q+00)*k*mb2d1rho*mb2d2rho**2*(0.5Q+00 + nbd0x))/                  &
     (4.Q+00*(k**2 + mb2d0rho)**3.5) -                                              &
    (25*(1 - etaphi/5.Q+00)*k*mb2d1rho**2*mb2d3rho*(0.5Q+00 + nbd0x))/                  &
     (2.Q+00*(k**2 + mb2d0rho)**3.5) +                                              &
    (5*(1 - etaphi/5.Q+00)*k*mb2d2rho*mb2d3rho*(0.5Q+00 + nbd0x))/                      &
     (k**2 + mb2d0rho)**2.5 + (5*(1 - etaphi/5.Q+00)*k*mb2d1rho*mb2d4rho*           &
       (0.5 + nbd0x))/(2.Q+00*(k**2 + mb2d0rho)**2.5) -                             &
    ((1 - etaphi/5.Q+00)*k*mb2d5rho*(0.5 + nbd0x))/(3.Q+00*(k**2 + mb2d0rho)**1.5) +    &
    (315*(1 - etaphi/5.Q+00)*k*mb2d1rho**5*nbd1x)/(16.Q+00*(k**2 + mb2d0rho)**5) -      &
    (175*(1 - etaphi/5.Q+00)*k*mb2d1rho**3*mb2d2rho*nbd1x)/                         &
     (4.Q+00*(k**2 + mb2d0rho)**4) +                                                &
    (75*(1 - etaphi/5.Q+00)*k*mb2d1rho*mb2d2rho**2*nbd1x)/                          &
     (4.Q+00*(k**2 + mb2d0rho)**3) +                                                &
    (25*(1 - etaphi/5.Q+00)*k*mb2d1rho**2*mb2d3rho*nbd1x)/                          &
     (2.Q+00*(k**2 + mb2d0rho)**3) -                                                &
    (5*(1 - etaphi/5.Q+00)*k*mb2d2rho*mb2d3rho*nbd1x)/(k**2 + mb2d0rho)**2 -        &
    (5*(1 - etaphi/5.Q+00)*k*mb2d1rho*mb2d4rho*nbd1x)/                              &
     (2.Q+00*(k**2 + mb2d0rho)**2) +                                                &
    ((1 - etaphi/5.Q+00)*k*mb2d5rho*nbd1x)/(3.Q+00*(k**2 + mb2d0rho)) -             &
    (35*(1 - etaphi/5.Q+00)*k*mb2d1rho**5*nbd2x)/(4.Q+00*(k**2 + mb2d0rho)**4.5) +  &
    (75*(1 - etaphi/5.Q+00)*k*mb2d1rho**3*mb2d2rho*nbd2x)/                          &
     (4.Q+00*(k**2 + mb2d0rho)**3.5) -                                              &
    (15*(1 - etaphi/5.Q+00)*k*mb2d1rho*mb2d2rho**2*nbd2x)/                          &
     (2.Q+00*(k**2 + mb2d0rho)**2.5) -                                              &
    (5*(1 - etaphi/5.Q+00)*k*mb2d1rho**2*mb2d3rho*nbd2x)/                           &
     (k**2 + mb2d0rho)**2.5 + (5*(1 - etaphi/5.Q+00)*k*mb2d2rho*mb2d3rho*nbd2x)/    &
     (3.Q+00*(k**2 + mb2d0rho)**1.5) +                                              &
    (5*(1 - etaphi/5.Q+00)*k*mb2d1rho*mb2d4rho*nbd2x)/                              &
     (6.Q+00*(k**2 + mb2d0rho)**1.5) +                                              &
    (35*(1 - etaphi/5.Q+00)*k*mb2d1rho**5*nbd3x)/(16.Q+00*(k**2 + mb2d0rho)**4) -   &
    (25*(1 - etaphi/5.Q+00)*k*mb2d1rho**3*mb2d2rho*nbd3x)/                          &
     (6.Q+00*(k**2 + mb2d0rho)**3) +                                                &
    (5*(1 - etaphi/5.Q+00)*k*mb2d1rho*mb2d2rho**2*nbd3x)/                           &
     (4.Q+00*(k**2 + mb2d0rho)**2) +                                                &
    (5*(1 - etaphi/5.Q+00)*k*mb2d1rho**2*mb2d3rho*nbd3x)/                           &
     (6.Q+00*(k**2 + mb2d0rho)**2) -                                                &
    (5*(1 - etaphi/5.Q+00)*k*mb2d1rho**5*nbd4x)/(16.Q+00*(k**2 + mb2d0rho)**3.5) +  &
    (5*(1 - etaphi/5.Q+00)*k*mb2d1rho**3*mb2d2rho*nbd4x)/                           &
     (12.Q+00*(k**2 + mb2d0rho)**2.5) +                                             &
    ((1 - etaphi/5.Q+00)*k*mb2d1rho**5*nbd5x)/(48.Q+00*(k**2 + mb2d0rho)**3)

  lft0=((1 - etapsi/4.Q+00)*k*(1 - nfalld0x))/(3.Q+00*Sqrt(k**2 + mf2d0rho))

  lft1=-((1 - etapsi/4.Q+00)*k*mf2d1rho*(1 - nfalld0x))/                            &
     (6.Q+00*(k**2 + mf2d0rho)**1.5) -                                              &
    ((1 - etapsi/4.Q+00)*k*mf2d1rho*nfalld1x)/(6.Q+00*(k**2 + mf2d0rho))

  lft2=((1 - etapsi/4.Q+00)*k*mf2d1rho**2*(1 - nfalld0x))/                          &
     (4.Q+00*(k**2 + mf2d0rho)**2.5) +                                              &
    ((1 - etapsi/4.Q+00)*k*mf2d1rho**2*nfalld1x)/(4.Q+00*(k**2 + mf2d0rho)**2) -    &
    ((1 - etapsi/4.Q+00)*k*mf2d1rho**2*nfalld2x)/(12.Q+00*(k**2 + mf2d0rho)**1.5)

  lft3=(-5*(1 - etapsi/4.Q+00)*k*mf2d1rho**3*(1 - nfalld0x))/                       &
     (8.Q+00*(k**2 + mf2d0rho)**3.5) -                                              &
    (5*(1 - etapsi/4.Q+00)*k*mf2d1rho**3*nfalld1x)/(8.Q+00*(k**2 + mf2d0rho)**3) +  &
    ((1 - etapsi/4.Q+00)*k*mf2d1rho**3*nfalld2x)/(4.Q+00*(k**2 + mf2d0rho)**2.5) -  &
    ((1 - etapsi/4.Q+00)*k*mf2d1rho**3*nfalld3x)/(24.Q+00*(k**2 + mf2d0rho)**2)

  lft4=(35*(1 - etapsi/4.Q+00)*k*mf2d1rho**4*(1 - nfalld0x))/                       &
     (16.Q+00*(k**2 + mf2d0rho)**4.5) +                                             &
    (35*(1 - etapsi/4.Q+00)*k*mf2d1rho**4*nfalld1x)/                                &
     (16.Q+00*(k**2 + mf2d0rho)**4) -                                               &
    (15*(1 - etapsi/4.Q+00)*k*mf2d1rho**4*nfalld2x)/                                &
     (16.Q+00*(k**2 + mf2d0rho)**3.5) +                                             &
    (5*(1 - etapsi/4.Q+00)*k*mf2d1rho**4*nfalld3x)/(24.Q+00*(k**2 + mf2d0rho)**3) - &
    ((1 - etapsi/4.Q+00)*k*mf2d1rho**4*nfalld4x)/(48.Q+00*(k**2 + mf2d0rho)**2.5)

  lft5=(-315*(1 - etapsi/4.Q+00)*k*mf2d1rho**5*(1 - nfalld0x))/                     &
     (32.Q+00*(k**2 + mf2d0rho)**5.5) -                                             &
    (315*(1 - etapsi/4.Q+00)*k*mf2d1rho**5*nfalld1x)/                               &
     (32.Q+00*(k**2 + mf2d0rho)**5) +                                               &
    (35*(1 - etapsi/4.Q+00)*k*mf2d1rho**5*nfalld2x)/                                &
     (8.Q+00*(k**2 + mf2d0rho)**4.5) -                                              &
    (35*(1 - etapsi/4.Q+00)*k*mf2d1rho**5*nfalld3x)/(32.Q+00*(k**2 + mf2d0rho)**4) +    &
    (5*(1 - etapsi/4.Q+00)*k*mf2d1rho**5*nfalld4x)/                                 &
     (32.Q+00*(k**2 + mf2d0rho)**3.5) -                                             &
    ((1 - etapsi/4.Q+00)*k*mf2d1rho**5*nfalld5x)/(96.Q+00*(k**2 + mf2d0rho)**3)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  k44pi2=k**4/4.Q+00/pi/pi

  dr0dtV=k44pi2*(3*lbt0(1)+lbt0(2)-4*2*Nc*lft0)
  dr1dtV=k44pi2*(3*lbt1(1)+lbt1(2)-4*2*Nc*lft1)
  dr2dtV=k44pi2*(3*lbt2(1)+lbt2(2)-4*2*Nc*lft2)
  dr3dtV=k44pi2*(3*lbt3(1)+lbt3(2)-4*2*Nc*lft3)
  dr4dtV=k44pi2*(3*lbt4(1)+lbt4(2)-4*2*Nc*lft4)
  dr5dtV=k44pi2*(3*lbt5(1)+lbt5(2)-4*2*Nc*lft5)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  dkappadt=(etaphi*lam1/2.Q+00-dr1dtV-etaphi*(lam1+kappa*lam2))/(lam1**3/c**2+lam2)

  dlam0dt=dr0dtV+(dkappadt+etaphi*kappa)*lam1
  dlam1dt=(etaphi*lam1*lam2/2.Q+00+lam1**3/c**2*(dr1dtV+etaphi*(lam1+kappa*lam2)))/(lam1**3/c**2+lam2)
  dlam2dt=2*etaphi*lam2+dr2dtV+(dkappadt+etaphi*kappa)*lam3
  dlam3dt=3*etaphi*lam3+dr3dtV+(dkappadt+etaphi*kappa)*lam4
  dlam4dt=4*etaphi*lam4+dr4dtV+(dkappadt+etaphi*kappa)*lam5
  dlam5dt=5*etaphi*lam5+dr5dtV+(dkappadt+etaphi*kappa)*lam6
  dlam6dt=0.Q+00
  dlam7dt=0.Q+00

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  dhdt=0.Q+00
  dZphidt=0.Q+00
  dZpsidt=0.Q+00
  dcdt=0.Q+00

  dydx(1)=dlam1dt
  dydx(2)=dlam2dt
  dydx(3)=dlam3dt
  dydx(4)=dlam4dt
  dydx(5)=dlam5dt
  dydx(6)=dlam6dt
  dydx(7)=dlam7dt
  dydx(Nv+1)=dlam0dt
  dydx((Nv+1)+1)=dhdt
  dydx((Nv+1)+(Nh+1)+1)=dZphidt
  dydx((Nv+1)+(Nh+1)+2)=dZpsidt
  dydx((Nv+1)+(Nh+1)+Nz+1)=dcdt
  dydx((Nv+1)+(Nh+1)+Nz+2)=dkappadt

end
