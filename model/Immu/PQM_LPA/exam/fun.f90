subroutine Fnb(x,T,nb)
!boson distribution function
  implicit none

  real(16) x(2), T
  real(16) nb(2)
  real(16) over(2)
  integer i

  over=x/T
  do i=1,2
  if(over(i) > 60.Q+00)then
    nb(i)=0.Q+00
  else
    nb(i)=1.Q+00/(exp(over(i))-1.Q+00)
  end if
  end do
end

subroutine nbdx(nb,nbd0x,nbd1x,nbd2x,nbd3x,nbd4x,nbd5x)
!Calculate the derivatives of fermi distribution functions
  implicit none

  real(16) nb(2)
  real(16) nbd0x(2),nbd1x(2),nbd2x(2),nbd3x(2),nbd4x(2),nbd5x(2)
  real(16) T

  common /Ttheta/ T

  nbd0x=nb

  nbd1x=-((nb*(1 + nb))/T)

  nbd2x=(nb*(1 + nb)*(1 + 2*nb))/T**2

  nbd3x=-((nb*(1 + nb)*(1 + 6*nb*(1 + nb)))/T**3)

  nbd4x=(nb*(1 + nb)*(1 + 2*nb)*(1 + 12*nb*(1 + nb)))/T**4

  nbd5x=-((nb*(1 + nb)*(1 + 30*nb*(1 + nb)*(1 + 2*nb)**2))/T**5)

end
