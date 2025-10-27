#!/bin/bash
rm *.mod
rm *.o
rm *.out
rm exe
rm buffer/*.DAT
rm buffer/*.dat
make
rm *.o
rm *.mod
./exe
