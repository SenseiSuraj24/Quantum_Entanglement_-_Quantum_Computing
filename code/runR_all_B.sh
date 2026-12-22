L=9; R=24
python3 runR.py $L $R shared 0 1 > logR_shared_$L.log 2>&1
for rho in 1 -1 0.5 -0.5; do python3 runR.py $L $R pair $rho 1 > logR_pair_${rho}_$L.log 2>&1; done
echo done > doneB
