set terminal qt enhanced size 800,600
set autoscale x
set autoscale y
set xlabel "x"
set ylabel "Résidu"
set grid
plot "results/test.dat" using 5:4 with lines lw 1.5 title "Résidu"

set logscale xy
pause -1