subroutine fityukawa(x,h)
!This subroutine calculate the kurtosis analytically

  implicit none

  real(16) x,h
  real(16) p0,p1,p2,p3,p4,p5,p6,p7,p8,p9
  real(16) p0data(250),p1data(250),p2data(250),p3data(250)
  real(16) p4data(250),p5data(250),p6data(250),p7data(250)
  real(16) p8data(250),p9data(250)
  integer iT,iv

  common /iTiv/ iT,iv
  common /parainput/ p0data,p1data,p2data,p3data,p4data,p5data,p6data,p7data,p8data,p9data

  p0=real(p0data(iv),kind=16)
  p1=real(p1data(iv),kind=16)
  p2=real(p2data(iv),kind=16)
  p3=real(p3data(iv),kind=16)
  p4=real(p4data(iv),kind=16)
  p5=real(p5data(iv),kind=16)
  p6=real(p6data(iv),kind=16)
  p7=real(p7data(iv),kind=16)
  p8=real(p8data(iv),kind=16)
  p9=real(p9data(iv),kind=16)

  h=p0+p1*x+p2*x**2+p3*x**3+p4*x**4+p5*x**5+p6*x**6+p7*x**7+p8*x**8+p9*x**9

end
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
subroutine BF_T(mp2,ms2,mf2,k,T,mu,l,lb,b2f1aPion,b2f1aSigma,b1f2Pion,b1f2Sigma)
!This subroutine calculate the kurtosis analytically

  implicit none

  real(16) pi,hc
  parameter(pi=3.141592653589793238462643383279Q+0)
  parameter(hc=197.33Q+0)
  real(16) Nc,Nf
  parameter(Nc=3.Q+0,Nf=2.Q+0)
  real(16) h,T,p0c,k,mu,p0
  real(16) l,lb,l_com,lb_com
  real(16) b2f1aPion,b2f1aPionI,b2f1aSigma,b2f1aSigmaI,b1f2Pion,b1f2PionI,b1f2Sigma,b1f2SigmaI
  complex(16) b2f1aPionC,b2f1aSigmaC,b1f2PionC,b1f2SigmaC
  real(16) nff,nfd1xf,nfd2xf,nfd3xf,nfd4xf,nfd5xf,nfa,nfd1xa,nfd2xa,nfd3xa,nfd4xa,nfd5xa
  real(16) nf0,nf1,nf2,nfd0x,nfd1x,nfd2x,nfd3x,nfd4x,nfd5x
  real(16) xff,xfa
  real(16) nb,nbd0x,nbd1x,nbd2x,nbd3x,nbd4x,nbd5x
  real(16) nbPion,nbd1xPion,nbd2xPion,nbd3xPion,nbd4xPion,nbd5xPion,nbSigma,nbd1xSigma,nbd2xSigma, &
          nbd3xSigma,nbd4xSigma,nbd5xSigma
  real(16) Fnb,Fnf0,Fnf1,Fnf2
  external Fnb,Fnf0,Fnf1,Fnf2
  real(16) zb,zf,mu0
  real(16) mp2,ms2,mf2

  zb=1.Q+0
  zf=1.Q+0
  mu0=0.Q+0

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  nb=Fnb((k*Sqrt(1 + mp2))/Sqrt(zb),T)
  call nbdx(nb,nbd0x,nbd1x,nbd2x,nbd3x,nbd4x,nbd5x)
  nbPion=nbd0x
  nbd1xPion=nbd1x
  nbd2xPion=nbd2x
  nbd3xPion=nbd3x
  nbd4xPion=nbd4x
  nbd5xPion=nbd5x

  nb=Fnb((k*Sqrt(1 + ms2))/Sqrt(zb),T)
  call nbdx(nb,nbd0x,nbd1x,nbd2x,nbd3x,nbd4x,nbd5x)
  nbSigma=nbd0x
  nbd1xSigma=nbd1x
  nbd2xSigma=nbd2x
  nbd3xSigma=nbd3x
  nbd4xSigma=nbd4x
  nbd5xSigma=nbd5x


  xff=-mu + (k*Sqrt(1 + mf2))/zf
  xfa=mu + (k*Sqrt(1 + mf2))/zf

  l=l_com
  lb=lb_com

  nf0=Fnf0(xff,T,l,lb)
  nf1=Fnf1(xff,T,l,lb)
  nf2=Fnf2(xff,T,l,lb)
  call nfdx(l,lb,nf0,nf1,nf2,nfd0x,nfd1x,nfd2x,nfd3x,nfd4x,nfd5x)
  nff=nfd0x
  nfd1xf=nfd1x
  nfd2xf=nfd2x
  nfd3xf=nfd3x
  nfd4xf=nfd4x
  nfd5xf=nfd5x



  nf0=Fnf0(xfa,T,lb,l)
  nf1=Fnf1(xfa,T,lb,l)
  nf2=Fnf2(xfa,T,lb,l)
  call nfdx(lb,l,nf0,nf1,nf2,nfd0x,nfd1x,nfd2x,nfd3x,nfd4x,nfd5x)
  nfa=nfd0x
  nfd1xa=nfd1x
  nfd2xa=nfd2x
  nfd3xa=nfd3x
  nfd4xa=nfd4x
  nfd5xa=nfd5x
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  p0=pi*T
  p0c=pi*(T-1./hc)*exp(-k/(pi*T))+pi*1./hc

  b2f1aPionC=-(k**2*(-((k*nbPion*(-mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mp2))/Sqrt(zb)))/  &
          ((1 + mp2)*((-mu0 + Complex(0,1)*p0 -                                 &
                  (k*Sqrt(1 + mp2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)      &
**2)) - (k*nbd1xPion)/                                                          &
        (2.Q+0*(1 + mp2)*((-mu0 + Complex(0,1)*p0 -                                &
               (k*Sqrt(1 + mp2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)) +      &
       (nbPion*Sqrt(zb))/                                                       &
        (2.Q+0*(1 + mp2)**1.5Q+0*((-mu0 + Complex(0,1)*p0 -                           &
               (k*Sqrt(1 + mp2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)) -      &
       (k*(-mu0 + Complex(0,1)*p0c - (k*Sqrt(1 + mp2))/Sqrt(zb)))/              &
        ((1 + mp2)*((-mu0 + Complex(0,1)*p0c -                                  &
                (k*Sqrt(1 + mp2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)**2     &
) + Sqrt(zb)/(2.Q+0*(1 + mp2)**1.5Q+0*                                                &
          ((-mu0 + Complex(0,1)*p0c - (k*Sqrt(1 + mp2))/Sqrt(zb))**2 -          &
            (k**2*(1 + mf2))/zf**2)) +                                          &
       (k*nbPion*(-mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mp2))/Sqrt(zb)))/        &
        ((1 + mp2)*((-mu0 + Complex(0,1)*p0 +                                   &
                (k*Sqrt(1 + mp2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)**2     &
) - (k*nbd1xPion)/                                                              &
        (2.Q+0*(1 + mp2)*((-mu0 + Complex(0,1)*p0 +                                &
               (k*Sqrt(1 + mp2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)) +      &
       (nbPion*Sqrt(zb))/                                                       &
        (2.Q+0*(1 + mp2)**1.5Q+0*((-mu0 + Complex(0,1)*p0 +                           &
               (k*Sqrt(1 + mp2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)) -      &
       (k**2*zf)/                                                               &
        (Sqrt(1 + mf2)*zb*(-((k**2*(1 + mp2))/zb) +                             &
             (-mu0 + Complex(0,1)*p0c + (k*Sqrt(1 + mf2))/zf)**2)**2) +         &
       ((k**2*nfa*zf)/                                                          &
           (Sqrt(1 + mf2)*zb*(-((k**2*(1 + mp2))/zb) +                          &
                (-mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf)**2)**2) +       &
          (k**2*nff*zf)/                                                        &
           (Sqrt(1 + mf2)*zb*(-((k**2*(1 + mp2))/zb) +                          &
                (mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf)**2)**2))/2.Q+0      &
+ ((k**2*nff*zf)/                                                               &
           (Sqrt(1 + mf2)*zb*(-((k**2*(1 + mp2))/zb) +                          &
                (-mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf)**2)**2) +       &
          (k**2*nfa*zf)/                                                        &
           (Sqrt(1 + mf2)*zb*(-((k**2*(1 + mp2))/zb) +                          &
                (mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf)**2)**2))/2.Q+0))/   &
  (2.Q+0*zb*zf**2)


  b2f1aPion=real(b2f1aPionC)
  b2f1aPionI=aimag(b2f1aPionC)

  b2f1aSigmaC=-(k**2*(-((k*nbSigma*(-mu0 + Complex(0,1)*p0 -                    &
              (k*Sqrt(1 + ms2))/Sqrt(zb)))/                                     &
          ((1 + ms2)*((-mu0 + Complex(0,1)*p0 -                                 &
                  (k*Sqrt(1 + ms2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)      &
**2)) - (k*nbd1xSigma)/                                                         &
        (2.Q+0*(1 + ms2)*((-mu0 + Complex(0,1)*p0 -                                &
               (k*Sqrt(1 + ms2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)) +      &
       (nbSigma*Sqrt(zb))/                                                      &
        (2.Q+0*(1 + ms2)**1.5Q+0*((-mu0 + Complex(0,1)*p0 -                           &
               (k*Sqrt(1 + ms2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)) -      &
       (k*(-mu0 + Complex(0,1)*p0c - (k*Sqrt(1 + ms2))/Sqrt(zb)))/              &
        ((1 + ms2)*((-mu0 + Complex(0,1)*p0c -                                  &
                (k*Sqrt(1 + ms2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)**2     &
) + Sqrt(zb)/(2.Q+0*(1 + ms2)**1.5Q+0*                                                &
          ((-mu0 + Complex(0,1)*p0c - (k*Sqrt(1 + ms2))/Sqrt(zb))**2 -          &
            (k**2*(1 + mf2))/zf**2)) +                                          &
       (k*nbSigma*(-mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + ms2))/Sqrt(zb)))/       &
        ((1 + ms2)*((-mu0 + Complex(0,1)*p0 +                                   &
                (k*Sqrt(1 + ms2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)**2     &
) - (k*nbd1xSigma)/                                                             &
        (2.Q+0*(1 + ms2)*((-mu0 + Complex(0,1)*p0 +                                &
               (k*Sqrt(1 + ms2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)) +      &
       (nbSigma*Sqrt(zb))/                                                      &
        (2.Q+0*(1 + ms2)**1.5Q+0*((-mu0 + Complex(0,1)*p0 +                           &
               (k*Sqrt(1 + ms2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)) -      &
       (k**2*zf)/                                                               &
        (Sqrt(1 + mf2)*zb*(-((k**2*(1 + ms2))/zb) +                             &
             (-mu0 + Complex(0,1)*p0c + (k*Sqrt(1 + mf2))/zf)**2)**2) +         &
       ((k**2*nfa*zf)/                                                          &
           (Sqrt(1 + mf2)*zb*(-((k**2*(1 + ms2))/zb) +                          &
                (-mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf)**2)**2) +       &
          (k**2*nff*zf)/                                                        &
           (Sqrt(1 + mf2)*zb*(-((k**2*(1 + ms2))/zb) +                          &
                (mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf)**2)**2))/2.Q+0     &
+ ((k**2*nff*zf)/                                                               &
           (Sqrt(1 + mf2)*zb*(-((k**2*(1 + ms2))/zb) +                          &
                (-mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf)**2)**2) +       &
          (k**2*nfa*zf)/                                                        &
           (Sqrt(1 + mf2)*zb*(-((k**2*(1 + ms2))/zb) +                          &
                (mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf)**2)**2))/2.Q+0))/   &
  (2.Q+0*zb*zf**2)


  b2f1aSigma=real(b2f1aSigmaC)
  b2f1aSigmaI=aimag(b2f1aSigmaC)

  b1f2PionC=-(k**2*((k*(-mu0 + Complex(0,1)*p0c + (k*Sqrt(1 + mf2))/zf))/       &
        ((1 + mf2)*(-((k**2*(1 + mp2))/zb) +                                    &
             (-mu0 + Complex(0,1)*p0c + (k*Sqrt(1 + mf2))/zf)**2)**2) -         &
       (k**2*nbPion*Sqrt(zb))/                                                  &
        (Sqrt(1 + mp2)*((-mu0 + Complex(0,1)*p0 -                               &
                (k*Sqrt(1 + mp2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)**      &
           2*zf**2) - (k**2*Sqrt(zb))/                                          &
        (Sqrt(1 + mp2)*((-mu0 + Complex(0,1)*p0c -                              &
                (k*Sqrt(1 + mp2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)**      &
           2*zf**2) - (k**2*nbPion*Sqrt(zb))/                                   &
        (Sqrt(1 + mp2)*((-mu0 + Complex(0,1)*p0 +                               &
                (k*Sqrt(1 + mp2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)**      &
           2*zf**2) + zf/                                                       &
        (2.Q+0*(1 + mf2)**1.5Q+0*(-((k**2*(1 + mp2))/zb) +                            &
            (-mu0 + Complex(0,1)*p0c + (k*Sqrt(1 + mf2))/zf)**2)) +             &
       ((k*nfd1xa)/                                                             &
           (2.Q+0*(1 + mf2)*(-((k**2*(1 + mp2))/zb) +                              &
               (-mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf)**2)) +           &
          (k*nfd1xf)/                                                           &
           (2.Q+0*(1 + mf2)*(-((k**2*(1 + mp2))/zb) +                              &
               (mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf)**2)) +            &
          (k*nfa*(-mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf))/              &
           ((1 + mf2)*(-((k**2*(1 + mp2))/zb) +                                 &
                (-mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf)**2)**2) +       &
          (k*nff*(mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf))/               &
           ((1 + mf2)*(-((k**2*(1 + mp2))/zb) +                                 &
                (mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf)**2)**2) -        &
          (nfa*zf)/                                                             &
           (2.Q+0*(1 + mf2)**1.5Q+0*                                                  &
             (-((k**2*(1 + mp2))/zb) +                                          &
               (-mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf)**2)) -           &
          (nff*zf)/                                                             &
           (2.Q+0*(1 + mf2)**1.5Q+0*                                                  &
             (-((k**2*(1 + mp2))/zb) +                                          &
               (mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf)**2)))/2.Q+0 +        &
       ((k*nfd1xf)/                                                             &
           (2.Q+0*(1 + mf2)*(-((k**2*(1 + mp2))/zb) +                              &
               (-mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf)**2)) +           &
          (k*nfd1xa)/                                                           &
           (2.Q+0*(1 + mf2)*(-((k**2*(1 + mp2))/zb) +                              &
               (mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf)**2)) -            &
          (k*nff*(-mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf))/              &
           ((1 + mf2)*(-((k**2*(1 + mp2))/zb) +                                 &
                (-mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf)**2)**2) -       &
          (k*nfa*(mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf))/               &
           ((1 + mf2)*(-((k**2*(1 + mp2))/zb) +                                 &
                (mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf)**2)**2) -        &
          (nff*zf)/                                                             &
           (2.Q+0*(1 + mf2)**1.5Q+0*                                                  &
             (-((k**2*(1 + mp2))/zb) +                                          &
               (-mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf)**2)) -           &
          (nfa*zf)/                                                             &
           (2.Q+0*(1 + mf2)**1.5*(-((k**2*(1 + mp2))/zb) +                         &
               (mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf)**2)))/2.Q+0))/       &
  (2.Q+0*zb*zf**2)


  b1f2Pion=real(b1f2PionC)
  b1f2PionI=aimag(b1f2PionC)

  b1f2SigmaC=-(k**2*((k*(-mu0 + Complex(0,1)*p0c + (k*Sqrt(1 + mf2))/zf))/      &
        ((1 + mf2)*(-((k**2*(1 + ms2))/zb) +                                    &
             (-mu0 + Complex(0,1)*p0c + (k*Sqrt(1 + mf2))/zf)**2)**2) -         &
       (k**2*nbSigma*Sqrt(zb))/                                                 &
        (Sqrt(1 + ms2)*((-mu0 + Complex(0,1)*p0 -                               &
                (k*Sqrt(1 + ms2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)**      &
           2*zf**2) - (k**2*Sqrt(zb))/                                          &
        (Sqrt(1 + ms2)*((-mu0 + Complex(0,1)*p0c -                              &
                (k*Sqrt(1 + ms2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)**      &
           2*zf**2) - (k**2*nbSigma*Sqrt(zb))/                                  &
        (Sqrt(1 + ms2)*((-mu0 + Complex(0,1)*p0 +                               &
                (k*Sqrt(1 + ms2))/Sqrt(zb))**2 - (k**2*(1 + mf2))/zf**2)**      &
           2*zf**2) + zf/                                                       &
        (2.Q+0*(1 + mf2)**1.5*(-((k**2*(1 + ms2))/zb) +                            &
            (-mu0 + Complex(0,1)*p0c + (k*Sqrt(1 + mf2))/zf)**2)) +             &
       ((k*nfd1xa)/                                                             &
           (2.Q+0*(1 + mf2)*(-((k**2*(1 + ms2))/zb) +                              &
               (-mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf)**2)) +           &
          (k*nfd1xf)/                                                           &
           (2.Q+0*(1 + mf2)*(-((k**2*(1 + ms2))/zb) +                              &
               (mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf)**2)) +            &
          (k*nfa*(-mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf))/              &
           ((1 + mf2)*(-((k**2*(1 + ms2))/zb) +                                 &
                (-mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf)**2)**2) +       &
          (k*nff*(mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf))/               &
           ((1 + mf2)*(-((k**2*(1 + ms2))/zb) +                                 &
                (mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf)**2)**2) -        &
          (nfa*zf)/                                                             &
           (2.Q+0*(1 + mf2)**1.5Q+0*                                                  &
             (-((k**2*(1 + ms2))/zb) +                                          &
               (-mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf)**2)) -           &
          (nff*zf)/                                                             &
           (2.Q+0*(1 + mf2)**1.5Q+0*                                                  &
             (-((k**2*(1 + ms2))/zb) +                                          &
               (mu0 + Complex(0,1)*p0 - (k*Sqrt(1 + mf2))/zf)**2)))/2.Q+0 +        &
       ((k*nfd1xf)/                                                             &
           (2.Q+0*(1 + mf2)*(-((k**2*(1 + ms2))/zb) +                              &
               (-mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf)**2)) +           &
          (k*nfd1xa)/                                                           &
           (2.Q+0*(1 + mf2)*(-((k**2*(1 + ms2))/zb) +                              &
               (mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf)**2)) -            &
          (k*nff*(-mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf))/              &
           ((1 + mf2)*(-((k**2*(1 + ms2))/zb) +                                 &
                (-mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf)**2)**2) -       &
          (k*nfa*(mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf))/               &
           ((1 + mf2)*(-((k**2*(1 + ms2))/zb) +                                 &
                (mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf)**2)**2) -        &
          (nff*zf)/                                                             &
           (2.Q+0*(1 + mf2)**1.5Q+0*                                                  &
             (-((k**2*(1 + ms2))/zb) +                                          &
               (-mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf)**2)) -           &
          (nfa*zf)/                                                             &
           (2.Q+0*(1 + mf2)**1.5Q+0*(-((k**2*(1 + ms2))/zb) +                         &
               (mu0 + Complex(0,1)*p0 + (k*Sqrt(1 + mf2))/zf)**2)))/2.Q+0))/       &
  (2.Q+0*zb*zf**2)


  b1f2Sigma=real(b1f2SigmaC)
  b1f2SigmaI=aimag(b1f2SigmaC)


end