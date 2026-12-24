set terminal qt enhanced size 800,600
set autoscale x
set autoscale y
set xlabel "n"
set ylabel "Temps"
set grid
set logscale xy
plot "results/perf_test.dat" using 1:2 with lines lw 1.5 title "Temps écoulé"

pause -1