set terminal qt enhanced size 800,600
set autoscale x
set autoscale y
set xlabel "x"
set ylabel "Résidu"
set grid
set logscale xy
plot "results/test.dat" using 6:5 with lines lw 1.5 title "Résidu"

pause -1