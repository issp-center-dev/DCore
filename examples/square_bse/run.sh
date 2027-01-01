#!/bin/sh

# ---------------------------------
# check path and environment variables

. ../tools/tools.sh

# check command
check_command dcore
check_command dcore_bse
check_command pomerol2dcore
check_command chiq_main.py
check_command chiq_post.py
check_command gen_qpath.py
check_command plot_chiq_path.py

# set NUM_PROC=1 if not defined
set_num_proc

# ---------------------------------
# create and move into a directory

rm -rf results
mkdir results
cd results || exit

# ---------------------------------
# DCore

ini=../dmft_square.in

echo ""
echo "##################"
echo " DCore"
echo "##################"
echo ""

echo "running dcore_pre..."
dcore_pre $ini || exit

echo "running dcore..."
dcore --np $NUM_PROC $ini || exit

echo "running dcore_check..."
dcore_check $ini || exit

# Generate q_path.dat (X0(q) is saved only on these q points; see X0q_qpoints_saved)
gen_qpath.py $ini ../qpath.in || exit

echo "running dcore_bse..."
dcore_bse --np $NUM_PROC $ini || exit

# ---------------------------------
# ChiQ

echo ""
echo "##################"
echo " ChiQ"
echo "##################"
echo ""

# Print version
chiq_main.py --version || exit

# BSE, chi0, RPA, RRPA
mpirun -np $NUM_PROC chiq_main.py ../bse.in || exit
chiq_post.py ../bse.in || exit

# Plot results (in the directory bse)
cd bse || exit
plot_chiq_path.py ../q_path.dat chi_q_eigen.dat || exit
plot_chiq_path.py ../q_path.dat chi0_q_eigen.dat --mode='chi0' || exit
plot_chiq_path.py ../q_path.dat chi_q_rpa_eigen.dat --mode='rpa' || exit
plot_chiq_path.py ../q_path.dat chi_q_rrpa_eigen.dat --mode='rrpa' || exit
