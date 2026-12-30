```text

$$$$$$$\  $$$$$$$$\  $$$$$$\  $$$$$$$\  $$\      $$\ $$$$$$$$\ 
$$  __$$\ $$  _____|$$  __$$\ $$  __$$\ $$$\    $$$ |$$  _____|
$$ |  $$ |$$ |      $$ /  $$ |$$ |  $$ |$$$$\  $$$$ |$$ |      
$$$$$$$  |$$$$$\    $$$$$$$$ |$$ |  $$ |$$\$$\$$ $$ |$$$$$\    
$$  __$$< $$  __|   $$  __$$ |$$ |  $$ |$$ \$$$  $$ |$$  __|   
$$ |  $$ |$$ |      $$ |  $$ |$$ |  $$ |$$ |\$  /$$ |$$ |      
$$ |  $$ |$$$$$$$$\ $$ |  $$ |$$$$$$$  |$$ | \_/ $$ |$$$$$$$$\ 
\__|  \__|\________|\__|  \__|\_______/ \__|     \__|\________|

----------------------------------------------------------------
----------------------------------------------------------------
----------------------------------------------------------------

Ceci est le fichier README qui va expliquer le contenu des fichiers et comment les utiliser.

Le code de ce projet est séparé en deux versions :
- Une version CPU dans le dossier cpu_version;
- Une version GPU dans le dossier gpu_version; 


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

Compilation Cmake :
-------------------

Pour le CPU :
-------------
Un fichier CMakeLists.txt est utilisé pour la compilation cmake, vous pouvez le modifier si vous voulez
une compilation debug ou release. Les librairies nécessaire sont Eigen et Toml et leur chemin est identique à celui utilisé pour le TP d'EDO.

Un script cmake_clean permet de supprimer l'exécutable, le Makefile et les fichiers cmake créés après compilation CMake.

Pour le GPU :
-------------
Un fichier CMakeLists.txt est aussi présent, mais comme nous en avons discuté à propos de celà, vous pouvez le modifier si besoin.
Néanmoins, vous pouvez utiliser le fichier CMakeLists.txt en suivant les étapes suivantes :
- Se placer dans le dossier contenant le CMakeLists.txt;
- Lancer cette commande dans le terminal Linux, cmake -S /content/ProjetCpp/gpu_version -B /content/ProjetCpp/gpu_version/build_cmake
- Se placer dans le dossier build_cmake et lancer cette commande, 
ln -sfn /content/ProjetCpp/gpu_version/build_cmake/_deps/toml11-src /content/ProjetCpp/gpu_version/build_cmake/_deps/toml11

Cela a pour but de créer un lien symbolique nommé toml11 vers le dossier source de toml11

- Finalement, lancer la compilation make dans le dossier build_cmake, l'exécutable se trouvera dans un dossier nommé build présent dans le dossier parent de build_cmake

Un script cmake_clean permet de supprimer l'exécutable et le dossier cmake_build.

 
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

Fichiers sources et fichier de paramètres toml:
-----------------------------------------------

Le dossier src, c'est le dossier source contenant les fichiers .cpp et .h.
Pour les ouvrir, vous avez le fichier open_files dans le dossier parent, le fichier est à lancer dans un terminal.
Cela va ouvrir tous les fichiers sources dans emacs, cela va aussi ouvrir le fichier de paramètres params.toml présent tout en haut de l'arborescence des dossiers.

Les fichiers sources sont les suivants (ils sont communs pour la version CPU et GPU):
- main : fichier main pour utiliser les fonctions définies dans les autres fichier sources;
- eq_helm : fichiers contenant la construction de la matrice A pour le système AX = b;
- source_term : fichiers construisant le second membre b;
- precond : fichiers contenant les préconditionneurs;
- meth_res : fichiers contenant les solverus linéaires, Gradient Conjugué, GMRES, BiCGSTAB et RBGS;
- mode_perf : fichiers contenant ce qu'il faut pour mesurer le temps que met un solveur à converger en fonction de la taille de la matrice A
              et écriture des résultats dans un fichier de sortie;
- create_file : fichiers contenant les fonctions pour l'écriture des fichiers de sortie pour les solutions et le résidu;
- gpfile_create : fichiers contenant les fonctions pour écrire les scripts gnuplot;
- parameters : fichiers contenant les paramètres relatif à la résolution des EDO;


Le fichier de paramètres params.toml présent tout en haut de l'arborescence des dossiers car il permet d'être utilisé avec l'exécutable CPU ou GPU.
L'utilité des paramètres présents dans ce fichier sont décris dans ce même fichier.


Exécution et fichiers de sortie :
---------------------------------

Après compilation avec make, vous pouvez lancer l'exécutable dans un terminal en faisant : [chemin_vers_build]/exec_Release (ou exec_Debug) [chemin_vers_le_fichier_toml].
Exemple : ./build/exec_Release ../params.toml si on se situe dans le dossier cpu_version.


Point important pour le nom des fichiers :
Quand vous donner un nom pour vos fichier, ils doivent être de la forme "[nom_de_votre_fichier].dat" par exemple "test.dat".
Si vous ne voulez pas de fichier de sorti, mettez une châine de caractère vide à savoir ceci : ""
Ne nommez surtout pas vos fichier comme ".dat"

Les fichiers de sorti sont enregistrés dans le dossier results et les fichiers script gnuplot créé par l'exécutable sont dans gnuplot_script.
Les fichiers de sortie relatif aux solutions sont nommé "[votre_nom_de_fichier]", par exemple "test.dat".
Les fichiers de sortie relatif aux résidus sont nommé "residu_[votre_nom_de_fichier]", par exemple "residu_test.dat".
Les fichiers de sortie relatif à l'étude du temps pour converger en fonction de la taille de la matrice A sont nommé "perf_[votre_nom_de_fichier]", par exemple "perf_test.dat".

Le scripts gnuplot sont créés si il n'y a pas de nom de fichier vide et sous réserve qu'il est valide (pas de ".dat").
Après lacement de l'exécutable, le terminal indique où sont stocké les scripts gnuplot qui viennent d'être créé.

Vous avez dans le dossier parent des dossiers results et gnuplot_script, le fichier clean_folder à lancer dans un terminal pour nettoyer le contenu des dossiers results et gnuplot_script.


Scripts "Spéciaux" :
--------------------

Finalement, vous avez le dossier special_script séparé en deux versions, donc deux dossiers, un nommé cpu et l'autre gpu.
Dans ces deux dossiers, vous avez des scipts à lancer sur terminal et le script gnuplot qui leur est associé.

Le script "script_multi_perf" permet de faire l'étude du temps nécessaire à la converge des 4 solveurs en fonction de la taille de la matrice A.
Le script récupère les fichiers toml depuis le dossier "toml_multi_perf", 4 fichiers toml, un pour chaque solveur.
Le script est lancé depuis le terminal et vous pouvez ajoutez des options pour surcharger les toml, c'est à dire modifier à la volée les 4 fichiers toml en même temps.

Donc pour lancer le scipt en se plaçant dans le dossier special_script/cpu par exemple vous faites :
./script_multi_perf [nombre_d'onde_k] [préconditionneur] [list_n_perf] [list_fix]

Par exemple : ./script_multi_perf 2.0 0 [10,20,30,40,50] [0.0], pour faire l'étude avec un k = 2.0, avec le préconditionneur identité, un nombre de noeuds allant de 10 à 50 et en ne fixant aucun axe.

Après exécution du script, lancer le script gnuplot gnuplot_multi_perf.gp pour voir les résultats.

/////

Pour ce qui est de "script_multi_residu" c'est la même chose qu'avant mais pour le résidu à unetaille de matrice fixée.

Donc pour lancer le scipt en se plaçant dans le dossier special_script/cpu par exemple vous faites :
./script_multi_residu [nombre_d'onde_k] [préconditionneur] [nombre_noeuds_selon_x] [nombre_noeuds_selon_y]

Par exemple : ./script_multi_perf 2.0 0 50 100, pour avoir l'évolution des résidus avec un k = 2.0, avec le préconditionneur identité, 50 noeuds sur les x et 100 sur les y.

Après exécution du script, lancer le script gnuplot gnuplot_multi_residu.gp pour voir les résultats.

/////

Point important :

Pour les deux scripts, on se place en 2D et on étudie le système matriciel AX = b avec le terme source f(x,y) =  "(2.0 * (m * pi)^2 - k^2) * sin(m*pi*x) * sin(m*pi*y)" et condition de Dirichet homogène sur les quatres bords ce qui permet d'avoir une solution exacte et d'avoir la matrice A symétrique.

////

Finalement, avoir lancé l'un des deux scripts deux fois, une fois sur CPU et une fois sur GPU avec les paramètres surchargeant les toml, vous pouvez superposer les deux résultats (CPU et GPU) en lançant "gnuplot_perf_cpu_gpu.gp" ou "gnuplot_residu_cpu_gpu.gp" présents dans le dossier special_script.











