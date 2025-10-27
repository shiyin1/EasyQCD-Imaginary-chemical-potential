program QM

  implicit none

  real(16) pi
  parameter(pi=3.14159265358979323846264338327950288419716939937510Q+00)
  real(16) T,theta 
  !temperature and imaginary chemical potential
  real(16) volume 
  real(16) l,lphi 
  !polyakov loop
  real(16) rho0,mPion,mSigma,mf,Vtotal,fpi,h,Zphi,Zpsi,c,kappa
  real(16) sigma_UV,kappa_UV_i,kappa_UV
  real(16) l_i,lphi_i,phitheta_i,l_ii,phitheta_ii
  integer cc,thetanum,N,Nmax,a
  logical stopp
  parameter(thetanum=3000,Nmax=1000)
  real(16) dtheta,Nnumb(2*Nmax+1),NB(2*Nmax+1)
  real(16) Vtheta(thetanum),Vtheta00
  real(16) P(2*Nmax+1),Z,Zcap(thetanum) 
  ! P is the distribution
  ! Z is canonicali potential,Zcap is grandcanonical potential
  real(16) Ptotal,chi2,chi4,chi2110
  real(16) mu_down,mu_up,mudelta
  integer nl,j,j1
  real(16),parameter :: jmumax=31

  common /Ttheta/ T,theta

  !open(unit=11,file='../N1.dat')
  !read(11,*) nl
  !close (11)

  open(unit=11,file='m1.dat')
  read(11,*) j1
  close (11)
  write(*,*)'load OK',j1
  j=j1

  mu_up=40.Q+0
  mu_down=-mu_up

!  mudelta=cos(pi*(j-0.5Q+00)/real(jmumax,kind=16))*(0.5Q+00*(mu_up-mu_down))+0.5Q+00*(mu_up+mu_down)
  mudelta=-3.Q+00+3.Q+00*Real(j-1,kind=16)!cos(pi*(j-0.5Q+00)/real(jmumax,kind=16))*(0.5Q+00*(mu_up-mu_down))+0.5Q+00*(mu_up+mu_down)

!  theta=0.Q+00
  Volume=(30.Q+00/T)**3

  l_ii=1.Q-10
  phitheta_ii=0.Q+00

  open(unit=50,file='./buffer/theta.dat')
  open(unit=51,file='./buffer/Vtotal.dat')
  open(unit=52,file='./buffer/l.dat')
  open(unit=53,file='./buffer/lphi+theta.dat')
  open(unit=54,file='./buffer/lphi.dat')
  open(unit=55,file='./buffer/fpi.dat')
  
  l_i=l_ii
  phitheta_i= phitheta_ii
  do cc=10,300
    T=real(cc,kind=16)
    theta=(mudelta/3.Q+00)/T
    lphi_i=phitheta_i-theta
    call selfEQ(kappa_UV_i,l_i,lphi_i,kappa_UV,l,lphi,rho0,mPion,mSigma,mf,Vtotal,fpi,h,Zphi,Zpsi,c,kappa)
    kappa_UV_i=kappa_UV
    l_i=l
    phitheta_i=lphi+theta
    write(*,*)"T=",cc
    write(*,*)"Vtotal=",vtotal
    write(*,*)"l=",l
    write(*,*)"lphi=",lphi
    write(*,*)"fpi=",fpi
    write(*,*)"mpi=",mpion
    write(50,*)theta
    write(51,*)vtotal
    write(52,*)l
    write(53,*)lphi+theta
    write(54,*)lphi
    write(55,*)fpi
    if (cc==0) then 
      Vtheta00=vtotal
    else
      Vtheta(cc)=Vtotal
    end if
  end do
  
  close(50)
  close(51)
  close(52)
  close(53)
  close(54)
  
end

