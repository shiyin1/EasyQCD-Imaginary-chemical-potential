subroutine nfdx(l,phi,x,nfd0x,nfd1x,nfd2x,nfd3x,nfd4x,nfd5x)
!Calculate the derivatives of fermi distribution functions
  implicit none

  real(16) l,phi,x,over
  real(16) nfd0x,nfd1x,nfd2x,nfd3x,nfd4x,nfd5x
  real(16) T,theta !temperature and chemical potential

  common /Ttheta/ T,theta

  over=x/T
  if(over > 60.Q+00)then
  nfd0x=0.Q+00
  nfd1x=0.Q+00
  nfd2x=0.Q+00
  nfd3x=0.Q+00
  nfd4x=0.Q+00
  nfd5x=0.Q+00
  else
  nfd0x=(2*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                          &
        Exp(3*over)*Cos(3*theta) +                                              &
        Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +         &
           9*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (5 + Exp(4*over))*Cos(phi + theta))))/                               &
    (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                   &
      2*Exp(3*over)*Cos(3*theta) +                                              &
      6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +             &
         3*Exp(2*over)*l*Cos(2*phi - theta) +                                   &
         (1 + Exp(4*over))*Cos(phi + theta)))

  nfd1x=(-2*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                         &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                           &
         (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                            &
         (6*Exp(3*over)*Cos(3*theta))/T +                                       &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                      &
             Cos(phi - 2*theta) +                                               &
            (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                            &
            (4*Exp(4*over)*Cos(phi + theta))/T)))/                              &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**2 +                            &
    (2*((6*Exp(4*over)*l**2)/T +                                                &
         (6*Exp(2*over)*(2 + Exp(2*over))*l**2)/T +                             &
         (3*Exp(3*over)*Cos(3*theta))/T +                                       &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                    &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +              &
            (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
            (4*Exp(4*over)*Cos(phi + theta))/T)))/                              &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
       2*Exp(3*over)*Cos(3*theta) +                                             &
       6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +            &
          3*Exp(2*over)*l*Cos(2*phi - theta) +                                  &
          (1 + Exp(4*over))*Cos(phi + theta)))

  nfd2x=(4*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                          &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                           &
          (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                           &
          (6*Exp(3*over)*Cos(3*theta))/T +                                      &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T +                         &
          6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                     &
              Cos(phi - 2*theta) +                                              &
             (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
             (4*Exp(4*over)*Cos(phi + theta))/T))**2)/                          &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**3 -                            &
    (2*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                              &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((36*Exp(6*over))/T**2 + (108*Exp(4*over)*l**2)/T**2 +                   &
         (36*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**2 +                         &
         (18*Exp(3*over)*Cos(3*theta))/T**2 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         6*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*                &
             Cos(phi - 2*theta) +                                               &
            (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (12*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T))/                         &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**2 -                            &
    (4*((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                           &
         (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                            &
         (6*Exp(3*over)*Cos(3*theta))/T +                                       &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                      &
             Cos(phi - 2*theta) +                                               &
            (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                            &
            (4*Exp(4*over)*Cos(phi + theta))/T))*                               &
       ((6*Exp(4*over)*l**2)/T +                                                &
         (6*Exp(2*over)*(2 + Exp(2*over))*l**2)/T +                             &
         (3*Exp(3*over)*Cos(3*theta))/T +                                       &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                    &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +              &
            (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
            (4*Exp(4*over)*Cos(phi + theta))/T)))/                              &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**2 +                            &
    (2*((36*Exp(4*over)*l**2)/T**2 +                                            &
         (12*Exp(2*over)*(2 + Exp(2*over))*l**2)/T**2 +                         &
         (9*Exp(3*over)*Cos(3*theta))/T**2 +                                    &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         Exp(over)*l*((16*Exp(3*over)*Cos(phi - 2*theta))/T**2 +                &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**2 +           &
            (36*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (2*Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                 &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +            &
              (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T))/                         &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
       2*Exp(3*over)*Cos(3*theta) +                                             &
       6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +            &
          3*Exp(2*over)*l*Cos(2*phi - theta) +                                  &
          (1 + Exp(4*over))*Cos(phi + theta)))

  nfd3x=(-12*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                        &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                           &
          (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                           &
          (6*Exp(3*over)*Cos(3*theta))/T +                                      &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T +                         &
          6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                     &
              Cos(phi - 2*theta) +                                              &
             (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
             (4*Exp(4*over)*Cos(phi + theta))/T))**3)/                          &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**4 -                            &
    (2*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                              &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((216*Exp(6*over))/T**3 + (504*Exp(4*over)*l**2)/T**3 +                  &
         (72*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**3 +                         &
         (54*Exp(3*over)*Cos(3*theta))/T**3 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**3 +                       &
         6*Exp(over)*l*((Exp(over)/T**3 + (27*Exp(3*over))/T**3)*               &
             Cos(phi - 2*theta) +                                               &
            (24*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                        &
            (64*Exp(4*over)*Cos(phi + theta))/T**3) +                           &
         (18*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*              &
               Cos(phi - 2*theta) +                                             &
              (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T +                      &
         (18*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**2))/                      &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**2 +                            &
    (12*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                             &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                           &
         (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                            &
         (6*Exp(3*over)*Cos(3*theta))/T +                                       &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                      &
             Cos(phi - 2*theta) +                                               &
            (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                            &
            (4*Exp(4*over)*Cos(phi + theta))/T))*                               &
       ((36*Exp(6*over))/T**2 + (108*Exp(4*over)*l**2)/T**2 +                   &
         (36*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**2 +                         &
         (18*Exp(3*over)*Cos(3*theta))/T**2 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         6*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*                &
             Cos(phi - 2*theta) +                                               &
            (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (12*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T))/                         &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**3 +                            &
    (12*((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                          &
          (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                           &
          (6*Exp(3*over)*Cos(3*theta))/T +                                      &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T +                         &
          6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                     &
              Cos(phi - 2*theta) +                                              &
             (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
             (4*Exp(4*over)*Cos(phi + theta))/T))**2*                           &
       ((6*Exp(4*over)*l**2)/T +                                                &
         (6*Exp(2*over)*(2 + Exp(2*over))*l**2)/T +                             &
         (3*Exp(3*over)*Cos(3*theta))/T +                                       &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                    &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +              &
            (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
            (4*Exp(4*over)*Cos(phi + theta))/T)))/                              &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**3 -                            &
    (6*((36*Exp(6*over))/T**2 + (108*Exp(4*over)*l**2)/T**2 +                   &
         (36*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**2 +                         &
         (18*Exp(3*over)*Cos(3*theta))/T**2 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         6*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*                &
             Cos(phi - 2*theta) +                                               &
            (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (12*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T)*                          &
       ((6*Exp(4*over)*l**2)/T +                                                &
         (6*Exp(2*over)*(2 + Exp(2*over))*l**2)/T +                             &
         (3*Exp(3*over)*Cos(3*theta))/T +                                       &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                    &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +              &
            (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
            (4*Exp(4*over)*Cos(phi + theta))/T)))/                              &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**2 +                            &
    (2*((168*Exp(4*over)*l**2)/T**3 +                                           &
         (24*Exp(2*over)*(2 + Exp(2*over))*l**2)/T**3 +                         &
         (27*Exp(3*over)*Cos(3*theta))/T**3 +                                   &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T**3 +                       &
         Exp(over)*l*((52*Exp(3*over)*Cos(phi - 2*theta))/T**3 +                &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**3 +           &
            (72*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                        &
            (64*Exp(4*over)*Cos(phi + theta))/T**3) +                           &
         (3*Exp(over)*l*((16*Exp(3*over)*Cos(phi - 2*theta))/T**2 +             &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**2 +         &
              (36*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T +                      &
         (3*Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                 &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +            &
              (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**2))/                      &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
       2*Exp(3*over)*Cos(3*theta) +                                             &
       6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +            &
          3*Exp(2*over)*l*Cos(2*phi - theta) +                                  &
          (1 + Exp(4*over))*Cos(phi + theta))) -                                &
    (6*((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                           &
         (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                            &
         (6*Exp(3*over)*Cos(3*theta))/T +                                       &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                      &
             Cos(phi - 2*theta) +                                               &
            (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                            &
            (4*Exp(4*over)*Cos(phi + theta))/T))*                               &
       ((36*Exp(4*over)*l**2)/T**2 +                                            &
         (12*Exp(2*over)*(2 + Exp(2*over))*l**2)/T**2 +                         &
         (9*Exp(3*over)*Cos(3*theta))/T**2 +                                    &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         Exp(over)*l*((16*Exp(3*over)*Cos(phi - 2*theta))/T**2 +                &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**2 +           &
            (36*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (2*Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                 &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +            &
              (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T))/                         &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**2

  nfd4x=(48*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                         &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                           &
          (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                           &
          (6*Exp(3*over)*Cos(3*theta))/T +                                      &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T +                         &
          6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                     &
              Cos(phi - 2*theta) +                                              &
             (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
             (4*Exp(4*over)*Cos(phi + theta))/T))**4)/                          &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**5 -                            &
    (2*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                              &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((1296*Exp(6*over))/T**4 + (2160*Exp(4*over)*l**2)/T**4 +                &
         (144*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**4 +                        &
         (162*Exp(3*over)*Cos(3*theta))/T**4 +                                  &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**4 +                       &
         6*Exp(over)*l*((Exp(over)/T**4 + (81*Exp(3*over))/T**4)*               &
             Cos(phi - 2*theta) +                                               &
            (48*Exp(2*over)*l*Cos(2*phi - theta))/T**4 +                        &
            (256*Exp(4*over)*Cos(phi + theta))/T**4) +                          &
         (24*Exp(over)*l*((Exp(over)/T**3 + (27*Exp(3*over))/T**3)*             &
               Cos(phi - 2*theta) +                                             &
              (24*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                      &
              (64*Exp(4*over)*Cos(phi + theta))/T**3))/T +                      &
         (36*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*              &
               Cos(phi - 2*theta) +                                             &
              (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T**2 +                   &
         (24*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**3))/                      &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**2 +                            &
    (16*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                             &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                           &
         (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                            &
         (6*Exp(3*over)*Cos(3*theta))/T +                                       &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                      &
             Cos(phi - 2*theta) +                                               &
            (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                            &
            (4*Exp(4*over)*Cos(phi + theta))/T))*                               &
       ((216*Exp(6*over))/T**3 + (504*Exp(4*over)*l**2)/T**3 +                  &
         (72*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**3 +                         &
         (54*Exp(3*over)*Cos(3*theta))/T**3 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**3 +                       &
         6*Exp(over)*l*((Exp(over)/T**3 + (27*Exp(3*over))/T**3)*               &
             Cos(phi - 2*theta) +                                               &
            (24*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                        &
            (64*Exp(4*over)*Cos(phi + theta))/T**3) +                           &
         (18*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*              &
               Cos(phi - 2*theta) +                                             &
              (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T +                      &
         (18*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**2))/                      &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**3 -                            &
    (72*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                             &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                           &
          (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                           &
          (6*Exp(3*over)*Cos(3*theta))/T +                                      &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T +                         &
          6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                     &
              Cos(phi - 2*theta) +                                              &
             (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
             (4*Exp(4*over)*Cos(phi + theta))/T))**2*                           &
       ((36*Exp(6*over))/T**2 + (108*Exp(4*over)*l**2)/T**2 +                   &
         (36*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**2 +                         &
         (18*Exp(3*over)*Cos(3*theta))/T**2 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         6*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*                &
             Cos(phi - 2*theta) +                                               &
            (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (12*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T))/                         &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**4 +                            &
    (12*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                             &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((36*Exp(6*over))/T**2 + (108*Exp(4*over)*l**2)/T**2 +                   &
          (36*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**2 +                        &
          (18*Exp(3*over)*Cos(3*theta))/T**2 +                                  &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T**2 +                      &
          6*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*               &
              Cos(phi - 2*theta) +                                              &
             (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                       &
             (16*Exp(4*over)*Cos(phi + theta))/T**2) +                          &
          (12*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                   &
                Cos(phi - 2*theta) +                                            &
               (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
               (4*Exp(4*over)*Cos(phi + theta))/T))/T)**2)/                     &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**3 -                            &
    (48*((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                          &
          (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                           &
          (6*Exp(3*over)*Cos(3*theta))/T +                                      &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T +                         &
          6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                     &
              Cos(phi - 2*theta) +                                              &
             (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
             (4*Exp(4*over)*Cos(phi + theta))/T))**3*                           &
       ((6*Exp(4*over)*l**2)/T +                                                &
         (6*Exp(2*over)*(2 + Exp(2*over))*l**2)/T +                             &
         (3*Exp(3*over)*Cos(3*theta))/T +                                       &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                    &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +              &
            (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
            (4*Exp(4*over)*Cos(phi + theta))/T)))/                              &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**4 -                            &
    (8*((216*Exp(6*over))/T**3 + (504*Exp(4*over)*l**2)/T**3 +                  &
         (72*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**3 +                         &
         (54*Exp(3*over)*Cos(3*theta))/T**3 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**3 +                       &
         6*Exp(over)*l*((Exp(over)/T**3 + (27*Exp(3*over))/T**3)*               &
             Cos(phi - 2*theta) +                                               &
            (24*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                        &
            (64*Exp(4*over)*Cos(phi + theta))/T**3) +                           &
         (18*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*              &
               Cos(phi - 2*theta) +                                             &
              (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T +                      &
         (18*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**2)*                       &
       ((6*Exp(4*over)*l**2)/T +                                                &
         (6*Exp(2*over)*(2 + Exp(2*over))*l**2)/T +                             &
         (3*Exp(3*over)*Cos(3*theta))/T +                                       &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                    &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +              &
            (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
            (4*Exp(4*over)*Cos(phi + theta))/T)))/                              &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**2 +                            &
    (48*((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                          &
         (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                            &
         (6*Exp(3*over)*Cos(3*theta))/T +                                       &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                      &
             Cos(phi - 2*theta) +                                               &
            (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                            &
            (4*Exp(4*over)*Cos(phi + theta))/T))*                               &
       ((36*Exp(6*over))/T**2 + (108*Exp(4*over)*l**2)/T**2 +                   &
         (36*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**2 +                         &
         (18*Exp(3*over)*Cos(3*theta))/T**2 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         6*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*                &
             Cos(phi - 2*theta) +                                               &
            (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (12*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T)*                          &
       ((6*Exp(4*over)*l**2)/T +                                                &
         (6*Exp(2*over)*(2 + Exp(2*over))*l**2)/T +                             &
         (3*Exp(3*over)*Cos(3*theta))/T +                                       &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                    &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +              &
            (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
            (4*Exp(4*over)*Cos(phi + theta))/T)))/                              &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**3 +                            &
    (2*((720*Exp(4*over)*l**2)/T**4 +                                           &
         (48*Exp(2*over)*(2 + Exp(2*over))*l**2)/T**4 +                         &
         (81*Exp(3*over)*Cos(3*theta))/T**4 +                                   &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T**4 +                       &
         Exp(over)*l*((160*Exp(3*over)*Cos(phi - 2*theta))/T**4 +               &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**4 +           &
            (144*Exp(2*over)*l*Cos(2*phi - theta))/T**4 +                       &
            (256*Exp(4*over)*Cos(phi + theta))/T**4) +                          &
         (4*Exp(over)*l*((52*Exp(3*over)*Cos(phi - 2*theta))/T**3 +             &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**3 +         &
              (72*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                      &
              (64*Exp(4*over)*Cos(phi + theta))/T**3))/T +                      &
         (6*Exp(over)*l*((16*Exp(3*over)*Cos(phi - 2*theta))/T**2 +             &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**2 +         &
              (36*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T**2 +                   &
         (4*Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                 &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +            &
              (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**3))/                      &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
       2*Exp(3*over)*Cos(3*theta) +                                             &
       6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +            &
          3*Exp(2*over)*l*Cos(2*phi - theta) +                                  &
          (1 + Exp(4*over))*Cos(phi + theta))) -                                &
    (8*((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                           &
         (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                            &
         (6*Exp(3*over)*Cos(3*theta))/T +                                       &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                      &
             Cos(phi - 2*theta) +                                               &
            (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                            &
            (4*Exp(4*over)*Cos(phi + theta))/T))*                               &
       ((168*Exp(4*over)*l**2)/T**3 +                                           &
         (24*Exp(2*over)*(2 + Exp(2*over))*l**2)/T**3 +                         &
         (27*Exp(3*over)*Cos(3*theta))/T**3 +                                   &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T**3 +                       &
         Exp(over)*l*((52*Exp(3*over)*Cos(phi - 2*theta))/T**3 +                &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**3 +           &
            (72*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                        &
            (64*Exp(4*over)*Cos(phi + theta))/T**3) +                           &
         (3*Exp(over)*l*((16*Exp(3*over)*Cos(phi - 2*theta))/T**2 +             &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**2 +         &
              (36*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T +                      &
         (3*Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                 &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +            &
              (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**2))/                      &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**2 +                            &
    (24*((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                          &
          (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                           &
          (6*Exp(3*over)*Cos(3*theta))/T +                                      &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T +                         &
          6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                     &
              Cos(phi - 2*theta) +                                              &
             (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
             (4*Exp(4*over)*Cos(phi + theta))/T))**2*                           &
       ((36*Exp(4*over)*l**2)/T**2 +                                            &
         (12*Exp(2*over)*(2 + Exp(2*over))*l**2)/T**2 +                         &
         (9*Exp(3*over)*Cos(3*theta))/T**2 +                                    &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         Exp(over)*l*((16*Exp(3*over)*Cos(phi - 2*theta))/T**2 +                &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**2 +           &
            (36*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (2*Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                 &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +            &
              (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T))/                         &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**3 -                            &
    (12*((36*Exp(6*over))/T**2 + (108*Exp(4*over)*l**2)/T**2 +                  &
         (36*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**2 +                         &
         (18*Exp(3*over)*Cos(3*theta))/T**2 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         6*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*                &
             Cos(phi - 2*theta) +                                               &
            (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (12*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T)*                          &
       ((36*Exp(4*over)*l**2)/T**2 +                                            &
         (12*Exp(2*over)*(2 + Exp(2*over))*l**2)/T**2 +                         &
         (9*Exp(3*over)*Cos(3*theta))/T**2 +                                    &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         Exp(over)*l*((16*Exp(3*over)*Cos(phi - 2*theta))/T**2 +                &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**2 +           &
            (36*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (2*Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                 &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +            &
              (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T))/                         &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**2

  nfd5x=(-240*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                       &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                           &
          (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                           &
          (6*Exp(3*over)*Cos(3*theta))/T +                                      &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T +                         &
          6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                     &
              Cos(phi - 2*theta) +                                              &
             (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
             (4*Exp(4*over)*Cos(phi + theta))/T))**5)/                          &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**6 -                            &
    (2*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                              &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((7776*Exp(6*over))/T**5 + (8928*Exp(4*over)*l**2)/T**5 +                &
         (288*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**5 +                        &
         (486*Exp(3*over)*Cos(3*theta))/T**5 +                                  &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**5 +                       &
         6*Exp(over)*l*((Exp(over)/T**5 + (243*Exp(3*over))/T**5)*              &
             Cos(phi - 2*theta) +                                               &
            (96*Exp(2*over)*l*Cos(2*phi - theta))/T**5 +                        &
            (1024*Exp(4*over)*Cos(phi + theta))/T**5) +                         &
         (30*Exp(over)*l*((Exp(over)/T**4 + (81*Exp(3*over))/T**4)*             &
               Cos(phi - 2*theta) +                                             &
              (48*Exp(2*over)*l*Cos(2*phi - theta))/T**4 +                      &
              (256*Exp(4*over)*Cos(phi + theta))/T**4))/T +                     &
         (60*Exp(over)*l*((Exp(over)/T**3 + (27*Exp(3*over))/T**3)*             &
               Cos(phi - 2*theta) +                                             &
              (24*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                      &
              (64*Exp(4*over)*Cos(phi + theta))/T**3))/T**2 +                   &
         (60*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*              &
               Cos(phi - 2*theta) +                                             &
              (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T**3 +                   &
         (30*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**4))/                      &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**2 +                            &
    (20*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                             &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                           &
         (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                            &
         (6*Exp(3*over)*Cos(3*theta))/T +                                       &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                      &
             Cos(phi - 2*theta) +                                               &
            (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                            &
            (4*Exp(4*over)*Cos(phi + theta))/T))*                               &
       ((1296*Exp(6*over))/T**4 + (2160*Exp(4*over)*l**2)/T**4 +                &
         (144*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**4 +                        &
         (162*Exp(3*over)*Cos(3*theta))/T**4 +                                  &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**4 +                       &
         6*Exp(over)*l*((Exp(over)/T**4 + (81*Exp(3*over))/T**4)*               &
             Cos(phi - 2*theta) +                                               &
            (48*Exp(2*over)*l*Cos(2*phi - theta))/T**4 +                        &
            (256*Exp(4*over)*Cos(phi + theta))/T**4) +                          &
         (24*Exp(over)*l*((Exp(over)/T**3 + (27*Exp(3*over))/T**3)*             &
               Cos(phi - 2*theta) +                                             &
              (24*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                      &
              (64*Exp(4*over)*Cos(phi + theta))/T**3))/T +                      &
         (36*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*              &
               Cos(phi - 2*theta) +                                             &
              (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T**2 +                   &
         (24*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**3))/                      &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**3 -                            &
    (120*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                            &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                           &
          (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                           &
          (6*Exp(3*over)*Cos(3*theta))/T +                                      &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T +                         &
          6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                     &
              Cos(phi - 2*theta) +                                              &
             (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
             (4*Exp(4*over)*Cos(phi + theta))/T))**2*                           &
       ((216*Exp(6*over))/T**3 + (504*Exp(4*over)*l**2)/T**3 +                  &
         (72*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**3 +                         &
         (54*Exp(3*over)*Cos(3*theta))/T**3 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**3 +                       &
         6*Exp(over)*l*((Exp(over)/T**3 + (27*Exp(3*over))/T**3)*               &
             Cos(phi - 2*theta) +                                               &
            (24*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                        &
            (64*Exp(4*over)*Cos(phi + theta))/T**3) +                           &
         (18*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*              &
               Cos(phi - 2*theta) +                                             &
              (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T +                      &
         (18*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**2))/                      &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**4 +                            &
    (480*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                            &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                           &
          (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                           &
          (6*Exp(3*over)*Cos(3*theta))/T +                                      &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T +                         &
          6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                     &
              Cos(phi - 2*theta) +                                              &
             (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
             (4*Exp(4*over)*Cos(phi + theta))/T))**3*                           &
       ((36*Exp(6*over))/T**2 + (108*Exp(4*over)*l**2)/T**2 +                   &
         (36*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**2 +                         &
         (18*Exp(3*over)*Cos(3*theta))/T**2 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         6*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*                &
             Cos(phi - 2*theta) +                                               &
            (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (12*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T))/                         &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**5 +                            &
    (40*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                             &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((216*Exp(6*over))/T**3 + (504*Exp(4*over)*l**2)/T**3 +                  &
         (72*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**3 +                         &
         (54*Exp(3*over)*Cos(3*theta))/T**3 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**3 +                       &
         6*Exp(over)*l*((Exp(over)/T**3 + (27*Exp(3*over))/T**3)*               &
             Cos(phi - 2*theta) +                                               &
            (24*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                        &
            (64*Exp(4*over)*Cos(phi + theta))/T**3) +                           &
         (18*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*              &
               Cos(phi - 2*theta) +                                             &
              (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T +                      &
         (18*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**2)*                       &
       ((36*Exp(6*over))/T**2 + (108*Exp(4*over)*l**2)/T**2 +                   &
         (36*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**2 +                         &
         (18*Exp(3*over)*Cos(3*theta))/T**2 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         6*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*                &
             Cos(phi - 2*theta) +                                               &
            (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (12*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T))/                         &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**3 -                            &
    (180*(1 + 3*Exp(2*over)*(2 + Exp(2*over))*l**2 +                            &
         Exp(3*over)*Cos(3*theta) +                                             &
         Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +        &
            9*Exp(2*over)*l*Cos(2*phi - theta) +                                &
            (5 + Exp(4*over))*Cos(phi + theta)))*                               &
       ((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                           &
         (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                            &
         (6*Exp(3*over)*Cos(3*theta))/T +                                       &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                      &
             Cos(phi - 2*theta) +                                               &
            (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                            &
            (4*Exp(4*over)*Cos(phi + theta))/T))*                               &
       ((36*Exp(6*over))/T**2 + (108*Exp(4*over)*l**2)/T**2 +                   &
          (36*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**2 +                        &
          (18*Exp(3*over)*Cos(3*theta))/T**2 +                                  &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T**2 +                      &
          6*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*               &
              Cos(phi - 2*theta) +                                              &
             (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                       &
             (16*Exp(4*over)*Cos(phi + theta))/T**2) +                          &
          (12*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                   &
                Cos(phi - 2*theta) +                                            &
               (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
               (4*Exp(4*over)*Cos(phi + theta))/T))/T)**2)/                     &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**4 +                            &
    (240*((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                         &
          (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                           &
          (6*Exp(3*over)*Cos(3*theta))/T +                                      &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T +                         &
          6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                     &
              Cos(phi - 2*theta) +                                              &
             (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
             (4*Exp(4*over)*Cos(phi + theta))/T))**4*                           &
       ((6*Exp(4*over)*l**2)/T +                                                &
         (6*Exp(2*over)*(2 + Exp(2*over))*l**2)/T +                             &
         (3*Exp(3*over)*Cos(3*theta))/T +                                       &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                    &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +              &
            (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
            (4*Exp(4*over)*Cos(phi + theta))/T)))/                              &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**5 -                            &
    (10*((1296*Exp(6*over))/T**4 + (2160*Exp(4*over)*l**2)/T**4 +               &
         (144*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**4 +                        &
         (162*Exp(3*over)*Cos(3*theta))/T**4 +                                  &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**4 +                       &
         6*Exp(over)*l*((Exp(over)/T**4 + (81*Exp(3*over))/T**4)*               &
             Cos(phi - 2*theta) +                                               &
            (48*Exp(2*over)*l*Cos(2*phi - theta))/T**4 +                        &
            (256*Exp(4*over)*Cos(phi + theta))/T**4) +                          &
         (24*Exp(over)*l*((Exp(over)/T**3 + (27*Exp(3*over))/T**3)*             &
               Cos(phi - 2*theta) +                                             &
              (24*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                      &
              (64*Exp(4*over)*Cos(phi + theta))/T**3))/T +                      &
         (36*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*              &
               Cos(phi - 2*theta) +                                             &
              (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T**2 +                   &
         (24*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**3)*                       &
       ((6*Exp(4*over)*l**2)/T +                                                &
         (6*Exp(2*over)*(2 + Exp(2*over))*l**2)/T +                             &
         (3*Exp(3*over)*Cos(3*theta))/T +                                       &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                    &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +              &
            (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
            (4*Exp(4*over)*Cos(phi + theta))/T)))/                              &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**2 +                            &
    (80*((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                          &
         (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                            &
         (6*Exp(3*over)*Cos(3*theta))/T +                                       &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                      &
             Cos(phi - 2*theta) +                                               &
            (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                            &
            (4*Exp(4*over)*Cos(phi + theta))/T))*                               &
       ((216*Exp(6*over))/T**3 + (504*Exp(4*over)*l**2)/T**3 +                  &
         (72*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**3 +                         &
         (54*Exp(3*over)*Cos(3*theta))/T**3 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**3 +                       &
         6*Exp(over)*l*((Exp(over)/T**3 + (27*Exp(3*over))/T**3)*               &
             Cos(phi - 2*theta) +                                               &
            (24*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                        &
            (64*Exp(4*over)*Cos(phi + theta))/T**3) +                           &
         (18*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*              &
               Cos(phi - 2*theta) +                                             &
              (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T +                      &
         (18*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**2)*                       &
       ((6*Exp(4*over)*l**2)/T +                                                &
         (6*Exp(2*over)*(2 + Exp(2*over))*l**2)/T +                             &
         (3*Exp(3*over)*Cos(3*theta))/T +                                       &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                    &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +              &
            (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
            (4*Exp(4*over)*Cos(phi + theta))/T)))/                              &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**3 -                            &
    (360*((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                         &
          (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                           &
          (6*Exp(3*over)*Cos(3*theta))/T +                                      &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T +                         &
          6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                     &
              Cos(phi - 2*theta) +                                              &
             (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
             (4*Exp(4*over)*Cos(phi + theta))/T))**2*                           &
       ((36*Exp(6*over))/T**2 + (108*Exp(4*over)*l**2)/T**2 +                   &
         (36*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**2 +                         &
         (18*Exp(3*over)*Cos(3*theta))/T**2 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         6*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*                &
             Cos(phi - 2*theta) +                                               &
            (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (12*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T)*                          &
       ((6*Exp(4*over)*l**2)/T +                                                &
         (6*Exp(2*over)*(2 + Exp(2*over))*l**2)/T +                             &
         (3*Exp(3*over)*Cos(3*theta))/T +                                       &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                    &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +              &
            (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
            (4*Exp(4*over)*Cos(phi + theta))/T)))/                              &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**4 +                            &
    (60*((36*Exp(6*over))/T**2 + (108*Exp(4*over)*l**2)/T**2 +                  &
          (36*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**2 +                        &
          (18*Exp(3*over)*Cos(3*theta))/T**2 +                                  &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T**2 +                      &
          6*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*               &
              Cos(phi - 2*theta) +                                              &
             (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                       &
             (16*Exp(4*over)*Cos(phi + theta))/T**2) +                          &
          (12*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                   &
                Cos(phi - 2*theta) +                                            &
               (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
               (4*Exp(4*over)*Cos(phi + theta))/T))/T)**2*                      &
       ((6*Exp(4*over)*l**2)/T +                                                &
         (6*Exp(2*over)*(2 + Exp(2*over))*l**2)/T +                             &
         (3*Exp(3*over)*Cos(3*theta))/T +                                       &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                    &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +              &
            (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
            (4*Exp(4*over)*Cos(phi + theta))/T)))/                              &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**3 +                            &
    (2*((2976*Exp(4*over)*l**2)/T**5 +                                          &
         (96*Exp(2*over)*(2 + Exp(2*over))*l**2)/T**5 +                         &
         (243*Exp(3*over)*Cos(3*theta))/T**5 +                                  &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T**5 +                       &
         Exp(over)*l*((484*Exp(3*over)*Cos(phi - 2*theta))/T**5 +               &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**5 +           &
            (288*Exp(2*over)*l*Cos(2*phi - theta))/T**5 +                       &
            (1024*Exp(4*over)*Cos(phi + theta))/T**5) +                         &
         (5*Exp(over)*l*((160*Exp(3*over)*Cos(phi - 2*theta))/T**4 +            &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**4 +         &
              (144*Exp(2*over)*l*Cos(2*phi - theta))/T**4 +                     &
              (256*Exp(4*over)*Cos(phi + theta))/T**4))/T +                     &
         (10*Exp(over)*l*((52*Exp(3*over)*Cos(phi - 2*theta))/T**3 +            &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**3 +         &
              (72*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                      &
              (64*Exp(4*over)*Cos(phi + theta))/T**3))/T**2 +                   &
         (10*Exp(over)*l*((16*Exp(3*over)*Cos(phi - 2*theta))/T**2 +            &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**2 +         &
              (36*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T**3 +                   &
         (5*Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                 &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +            &
              (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**4))/                      &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
       2*Exp(3*over)*Cos(3*theta) +                                             &
       6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +            &
          3*Exp(2*over)*l*Cos(2*phi - theta) +                                  &
          (1 + Exp(4*over))*Cos(phi + theta))) -                                &
    (10*((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                          &
         (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                            &
         (6*Exp(3*over)*Cos(3*theta))/T +                                       &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                      &
             Cos(phi - 2*theta) +                                               &
            (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                            &
            (4*Exp(4*over)*Cos(phi + theta))/T))*                               &
       ((720*Exp(4*over)*l**2)/T**4 +                                           &
         (48*Exp(2*over)*(2 + Exp(2*over))*l**2)/T**4 +                         &
         (81*Exp(3*over)*Cos(3*theta))/T**4 +                                   &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T**4 +                       &
         Exp(over)*l*((160*Exp(3*over)*Cos(phi - 2*theta))/T**4 +               &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**4 +           &
            (144*Exp(2*over)*l*Cos(2*phi - theta))/T**4 +                       &
            (256*Exp(4*over)*Cos(phi + theta))/T**4) +                          &
         (4*Exp(over)*l*((52*Exp(3*over)*Cos(phi - 2*theta))/T**3 +             &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**3 +         &
              (72*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                      &
              (64*Exp(4*over)*Cos(phi + theta))/T**3))/T +                      &
         (6*Exp(over)*l*((16*Exp(3*over)*Cos(phi - 2*theta))/T**2 +             &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**2 +         &
              (36*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T**2 +                   &
         (4*Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                 &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +            &
              (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**3))/                      &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**2 +                            &
    (40*((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                          &
          (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                           &
          (6*Exp(3*over)*Cos(3*theta))/T +                                      &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T +                         &
          6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                     &
              Cos(phi - 2*theta) +                                              &
             (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
             (4*Exp(4*over)*Cos(phi + theta))/T))**2*                           &
       ((168*Exp(4*over)*l**2)/T**3 +                                           &
         (24*Exp(2*over)*(2 + Exp(2*over))*l**2)/T**3 +                         &
         (27*Exp(3*over)*Cos(3*theta))/T**3 +                                   &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T**3 +                       &
         Exp(over)*l*((52*Exp(3*over)*Cos(phi - 2*theta))/T**3 +                &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**3 +           &
            (72*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                        &
            (64*Exp(4*over)*Cos(phi + theta))/T**3) +                           &
         (3*Exp(over)*l*((16*Exp(3*over)*Cos(phi - 2*theta))/T**2 +             &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**2 +         &
              (36*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T +                      &
         (3*Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                 &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +            &
              (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**2))/                      &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**3 -                            &
    (20*((36*Exp(6*over))/T**2 + (108*Exp(4*over)*l**2)/T**2 +                  &
         (36*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**2 +                         &
         (18*Exp(3*over)*Cos(3*theta))/T**2 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         6*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*                &
             Cos(phi - 2*theta) +                                               &
            (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (12*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T)*                          &
       ((168*Exp(4*over)*l**2)/T**3 +                                           &
         (24*Exp(2*over)*(2 + Exp(2*over))*l**2)/T**3 +                         &
         (27*Exp(3*over)*Cos(3*theta))/T**3 +                                   &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T**3 +                       &
         Exp(over)*l*((52*Exp(3*over)*Cos(phi - 2*theta))/T**3 +                &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**3 +           &
            (72*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                        &
            (64*Exp(4*over)*Cos(phi + theta))/T**3) +                           &
         (3*Exp(over)*l*((16*Exp(3*over)*Cos(phi - 2*theta))/T**2 +             &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**2 +         &
              (36*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T +                      &
         (3*Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                 &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +            &
              (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**2))/                      &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**2 -                            &
    (120*((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                         &
          (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                           &
          (6*Exp(3*over)*Cos(3*theta))/T +                                      &
          (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +        &
               3*Exp(2*over)*l*Cos(2*phi - theta) +                             &
               (1 + Exp(4*over))*Cos(phi + theta)))/T +                         &
          6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                     &
              Cos(phi - 2*theta) +                                              &
             (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                           &
             (4*Exp(4*over)*Cos(phi + theta))/T))**3*                           &
       ((36*Exp(4*over)*l**2)/T**2 +                                            &
         (12*Exp(2*over)*(2 + Exp(2*over))*l**2)/T**2 +                         &
         (9*Exp(3*over)*Cos(3*theta))/T**2 +                                    &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         Exp(over)*l*((16*Exp(3*over)*Cos(phi - 2*theta))/T**2 +                &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**2 +           &
            (36*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (2*Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                 &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +            &
              (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T))/                         &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**4 -                            &
    (20*((216*Exp(6*over))/T**3 + (504*Exp(4*over)*l**2)/T**3 +                 &
         (72*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**3 +                         &
         (54*Exp(3*over)*Cos(3*theta))/T**3 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**3 +                       &
         6*Exp(over)*l*((Exp(over)/T**3 + (27*Exp(3*over))/T**3)*               &
             Cos(phi - 2*theta) +                                               &
            (24*Exp(2*over)*l*Cos(2*phi - theta))/T**3 +                        &
            (64*Exp(4*over)*Cos(phi + theta))/T**3) +                           &
         (18*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*              &
               Cos(phi - 2*theta) +                                             &
              (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                      &
              (16*Exp(4*over)*Cos(phi + theta))/T**2))/T +                      &
         (18*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T**2)*                       &
       ((36*Exp(4*over)*l**2)/T**2 +                                            &
         (12*Exp(2*over)*(2 + Exp(2*over))*l**2)/T**2 +                         &
         (9*Exp(3*over)*Cos(3*theta))/T**2 +                                    &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         Exp(over)*l*((16*Exp(3*over)*Cos(phi - 2*theta))/T**2 +                &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**2 +           &
            (36*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (2*Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                 &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +            &
              (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T))/                         &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**2 +                            &
    (120*((6*Exp(6*over))/T + (18*Exp(4*over)*l**2)/T +                         &
         (18*Exp(2*over)*(1 + Exp(2*over))*l**2)/T +                            &
         (6*Exp(3*over)*Cos(3*theta))/T +                                       &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T +                          &
         6*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*Cos(phi - 2*theta) +  &
            (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                            &
            (4*Exp(4*over)*Cos(phi + theta))/T))*                               &
       ((36*Exp(6*over))/T**2 + (108*Exp(4*over)*l**2)/T**2 +                   &
         (36*Exp(2*over)*(1 + Exp(2*over))*l**2)/T**2 +                         &
         (18*Exp(3*over)*Cos(3*theta))/T**2 +                                   &
         (6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +         &
              3*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (1 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         6*Exp(over)*l*((Exp(over)/T**2 + (9*Exp(3*over))/T**2)*                &
             Cos(phi - 2*theta) +                                               &
            (12*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (12*Exp(over)*l*((Exp(over)/T + (3*Exp(3*over))/T)*                    &
               Cos(phi - 2*theta) +                                             &
              (6*Exp(2*over)*l*Cos(2*phi - theta))/T +                          &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T)*                          &
       ((36*Exp(4*over)*l**2)/T**2 +                                            &
         (12*Exp(2*over)*(2 + Exp(2*over))*l**2)/T**2 +                         &
         (9*Exp(3*over)*Cos(3*theta))/T**2 +                                    &
         (Exp(over)*l*(2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta) +       &
              9*Exp(2*over)*l*Cos(2*phi - theta) +                              &
              (5 + Exp(4*over))*Cos(phi + theta)))/T**2 +                       &
         Exp(over)*l*((16*Exp(3*over)*Cos(phi - 2*theta))/T**2 +                &
            (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T**2 +           &
            (36*Exp(2*over)*l*Cos(2*phi - theta))/T**2 +                        &
            (16*Exp(4*over)*Cos(phi + theta))/T**2) +                           &
         (2*Exp(over)*l*((4*Exp(3*over)*Cos(phi - 2*theta))/T +                 &
              (2*Exp(over)*(2 + Exp(2*over))*Cos(phi - 2*theta))/T +            &
              (18*Exp(2*over)*l*Cos(2*phi - theta))/T +                         &
              (4*Exp(4*over)*Cos(phi + theta))/T))/T))/                         &
     (1 + Exp(6*over) + 9*Exp(2*over)*(1 + Exp(2*over))*l**2 +                  &
        2*Exp(3*over)*Cos(3*theta) +                                            &
        6*Exp(over)*l*((Exp(over) + Exp(3*over))*Cos(phi - 2*theta) +           &
           3*Exp(2*over)*l*Cos(2*phi - theta) +                                 &
           (1 + Exp(4*over))*Cos(phi + theta)))**3
  end if
end
