set terminal qt enhanced size 800,600
set autoscale x
set autoscale y
set xlabel "x"
set ylabel "u(x)"
set grid
plot "results/test.dat" using 1:2 with lines lw 1.5 title "Solution approchée"

replot "results/test.dat" using 1:3 with lines lw 1.5 title "Solution exacte"

pause -1