OBJ=QM.f90 FRG.o derivs.o initial.o odeint.o gapEq.o phypoint.o newt.o fun.o dtVdiff1.o dtVdiff2.o GAULEG.o intLin.o nfdx.o selfEQ.o vInf.o PolyakovEq.o
F77=gfortran

exe: $(OBJ)
	$(F77) -o exe -O2 $(OBJ) $(LIBS)

derivs.o: derivs.f90
	$(F77)  -c -O2 derivs.f90

initial.o: initial.f90
	$(F77)  -c -O2 initial.f90

odeint.o: odeint.f90
	$(F77)  -c -O2 odeint.f90

phypoint.o: phypoint.f90
	$(F77)  -c -O2 phypoint.f90

gapEq.o: gapEq.f90
	$(F77)  -c -O2 gapEq.f90

newt.o: newt.f90
	$(F77)  -c -O2 newt.f90

fun.o: fun.f90
	$(F77)  -c -O2 fun.f90

dtVdiff1.o: dtVdiff1.f90
	$(F77)  -c -O2 dtVdiff1.f90

dtVdiff2.o: dtVdiff2.f90
	$(F77)  -c -O2 dtVdiff2.f90

GAULEG.o: GAULEG.f90
	$(F77)  -c -O2 GAULEG.f90

intLin.o: intLin.f90
	$(F77)  -c -O2 intLin.f90

FRG.o: FRG.f90
	$(F77)  -c -O2 FRG.f90

nfdx.o: nfdx.f90
	$(F77)  -c -O2 nfdx.f90

PolyakovEq.o: PolyakovEq.f90
	$(F77)  -c -O2 PolyakovEq.f90

selfEQ.o: selfEQ.f90
	$(F77)  -c -O2 selfEQ.f90

vInf.o: vInf.f90
	$(F77)  -c -O2 vInf.f90

