script_path = (exists("ARG0") ? ARG0 : "gnuplot_perf_cpu_gpu.gp")
script_dir  = system("cd \"$(dirname \"" . script_path . "\")\" && pwd")

cpu_dir     = script_dir . "/../cpu_version"
gpu_dir     = script_dir . "/../gpu_version"

set terminal qt enhanced size 800,600
set autoscale x
set autoscale y
set xlabel "Taille N de la matrice A"
set ylabel "Temps d'exécution (s)"
set grid
set logscale xy
set key top left

plot cpu_dir . "/results/perf_study_GC.dat"       using 1:2 with linespoints lw 1.8 pt 7 ps 0.8 lc rgb "#E41A1C" title "Gradient Conjugué (GC)", \
     cpu_dir . "/results/perf_study_GMRES.dat"    using 1:2 with linespoints lw 1.8 pt 7 ps 0.8 lc rgb "#377EB8" title "GMRES", \
     cpu_dir . "/results/perf_study_BiCGSTAB.dat" using 1:2 with linespoints lw 1.8 pt 7 ps 0.8 lc rgb "#4DAF4A" title "BiCGSTAB", \
     cpu_dir . "/results/perf_study_RBGS.dat"     using 1:2 with linespoints lw 1.8 pt 7 ps 0.8 lc rgb "#FF7F00" title "Red-Black Gauss-Seidel (RBGS)"

replot gpu_dir . "/results/perf_study_GC_GPU.dat"       using 1:2 with linespoints lt 0 lw 1.8 pt 5 ps 0.8 lc rgb "#E41A1C" notitle, \
       gpu_dir . "/results/perf_study_GMRES_GPU.dat"    using 1:2 with linespoints lt 0 lw 1.8 pt 5 ps 0.8 lc rgb "#377EB8" notitle, \
       gpu_dir . "/results/perf_study_BiCGSTAB_GPU.dat" using 1:2 with linespoints lt 0 lw 1.8 pt 5 ps 0.8 lc rgb "#4DAF4A" notitle, \
       gpu_dir . "/results/perf_study_RBGS_GPU.dat"     using 1:2 with linespoints lt 0 lw 1.8 pt 5 ps 0.8 lc rgb "#FF7F00" notitle

pause -1
