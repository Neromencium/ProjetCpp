set terminal qt enhanced size 800,600
set pm3d
set autoscale x
set autoscale y
set autoscale z
set xlabel "x"
set ylabel "y"
set zlabel "u(x,y)"
set grid
splot "results/test.dat" using 1:2:3 with lines lw 1.5 title "Solution approchée"

replot "results/test.dat" using 1:2:4 with lines lw 1.5 title "Solution exacte"

pause -1