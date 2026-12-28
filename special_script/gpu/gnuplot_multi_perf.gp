script_path = (exists("ARG0") ? ARG0 : "gnuplot_multi_perf.gp")
script_dir  = system("cd \"$(dirname \"" . script_path . "\")\" && pwd")
gpu_dir     = script_dir . "/../../gpu_version"

set terminal qt enhanced size 800,600
set autoscale x
set autoscale y
set xlabel "Taille N de la matrice A"
set ylabel "Temps d'exécution (s)"
set grid
set logscale xy
set key top left

plot gpu_dir . "/results/perf_study_GC_GPU.dat"       using 1:2 with linespoints lw 1.8 pt 7 ps 0.8 lc rgb "#E41A1C" title "Gradient Conjugué (GC)", \
     gpu_dir . "/results/perf_study_GMRES_GPU.dat"    using 1:2 with linespoints lw 1.8 pt 7 ps 0.8 lc rgb "#377EB8" title "GMRES", \
     gpu_dir . "/results/perf_study_BiCGSTAB_GPU.dat" using 1:2 with linespoints lw 1.8 pt 7 ps 0.8 lc rgb "#4DAF4A" title "BiCGSTAB", \
     gpu_dir . "/results/perf_study_RBGS_GPU.dat"     using 1:2 with linespoints lw 1.8 pt 7 ps 0.8 lc rgb "#FF7F00" title "Red-Black Gauss-Seidel (RBGS)"

pause -1
