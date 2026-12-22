for L in 5 6 7 8; do
 case $L in 5) R=96;; 6) R=96;; 7) R=64;; 8) R=48;; esac
 python3 runR.py $L $R shared 0 1 > logR_shared_$L.log 2>&1
 for rho in 1 -1 0.5 -0.5; do python3 runR.py $L $R pair $rho 1 > logR_pair_${rho}_$L.log 2>&1; done
done
echo done > doneA
