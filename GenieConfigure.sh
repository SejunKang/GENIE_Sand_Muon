#!/bin/bash

cd ~/genie

make clean

./configure \
  --prefix=$HOME/genie-install \
  --with-root=$ROOTSYS \
  --disable-pythia6 \
  --enable-pythia8 \
  --with-pythia8-inc=$PYTHIA8/include \
  --with-pythia8-lib=$PYTHIA8/lib \
  --disable-lhapdf5 \
  --enable-lhapdf6 \
  --with-lhapdf6-inc=$HOME/lhapdf/include \
  --with-lhapdf6-lib=$HOME/lhapdf/lib

make
