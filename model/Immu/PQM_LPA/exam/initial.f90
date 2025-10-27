subroutine initial(Nflow,yflow)
!make the initialization

  implicit none
  integer Nflow
  real(16) yflow(Nflow) !sigma is the fixed expansion point at UV
  integer N_str(4) !store the structure of functions of ODE
  integer Nv,Nh,Nz,Nck
  real(16) lam0,lam1,lam2,lam3,lam4,lam5,lam6,lam7
  real(16) h
  real(16) Zphi,Zpsi
  real(16) c,kappa
  real(16) pi
  parameter(pi=3.14159265358979323846264338327950288419716939937510Q+00)
  real(16) lambda,nu

  common /strucFun/ N_str

  Nv=N_str(1)
  Nh=N_str(2)
  Nz=N_str(3)
  Nck=N_str(4)

  lambda=5.7Q+00
  nu=(482.Q+00)**2

  h=6.5Q+00
!expansion coefficients of Yukawa coupling

  c=1.7Q-3*(1000.Q+00)**3  !explicit chiral symmetry breaking term

  kappa=((-2*nu)/lambda + (2**(2/3.Q+00)*nu**2)/                      &
     (27*c**2*lambda**4 + 4*lambda**3*nu**3 +                                 &
        3*Sqrt(3.Q+00)*Sqrt(27*c**4*lambda**8 + 8*c**2*lambda**7*nu**3))**         &
      (1/3.Q+00) + (27*c**2*lambda**4 + 4*lambda**3*nu**3 +           &
        3*Sqrt(3.Q+00)*Sqrt(27*c**4*lambda**8 + 8*c**2*lambda**7*nu**3))**         &
      (1/3.Q+00)/(2**(2/3.Q+00)*lambda**2))/3.Q+00

  lam0=(kappa**2*lambda)/2.Q+0+nu*kappa
  lam1=kappa*lambda+nu
  lam2=lambda
  lam3=0.Q+00
  lam4=0.Q+00
  lam5=0.Q+00
  lam6=0.Q+00
  lam7=0.Q+00
!expansion coefficients of effective potential V

  Zphi=1.Q+00 !meson wave function renormalization
  Zpsi=1.Q+00 !quark wave function renormalization

  yflow(1)=lam1
  yflow(2)=lam2
  yflow(3)=lam3
  yflow(4)=lam4
  yflow(5)=lam5
  yflow(6)=lam6
  yflow(7)=lam7
  yflow(Nv+1)=lam0
  yflow((Nv+1)+1)=h
  yflow((Nv+1)+(Nh+1)+1)=Zphi
  yflow((Nv+1)+(Nh+1)+2)=Zpsi
  yflow((Nv+1)+(Nh+1)+Nz+1)=c
  yflow((Nv+1)+(Nh+1)+Nz+2)=kappa

end

