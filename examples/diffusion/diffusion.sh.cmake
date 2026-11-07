#!@BASH_PROGRAM@

@MPIEXEC@ @MPIEXEC_NUMPROC_FLAG@ @NPROC@ ./@KIT_EXE_NAME@ @KIT_INP_NAME@ #-rg_type ellipse -rg_ellipse_center -154.5 -rg_ellipse_radius 154.5 -rg_ellipse_vscale 0.1 -eps_plot_eigs
ls -1 @KIT_NAME@*.xmf | sort -g -k 1.@KIT_NAME_LENGTH@ > @KIT_NAME@.visit
