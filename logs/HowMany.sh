#!/bin/bash

grep -cF 'Selected target material =' log_1.txt log_2.txt |
awk -F: '{print; sum += $NF} END {print "Total:", sum}'
