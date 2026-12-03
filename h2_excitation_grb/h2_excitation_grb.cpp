// h2_excitation_grb.cpp 
// Important notes:
// The Gauss unit system is adopted elsewhere, exceptions: arguments of the cross sections, 
// concentration [cm-3]

#ifndef _USE_MATH_DEFINES
#define _USE_MATH_DEFINES
#endif

#define _CRT_SECURE_NO_WARNINGS

// SUNDIALS CVODE solver headers
// works only with static libraries (shared must not be installed)
#include <cvode/cvode.h>               /* prototypes for CVODE fcts., consts.  */
#include <nvector/nvector_serial.h>    /* access to serial N_Vector            */
#include <sunmatrix/sunmatrix_dense.h> /* access to dense SUNMatrix            */
#include <sunlinsol/sunlinsol_dense.h> /* access to dense SUNLinearSolver      */
#include <sundials/sundials_types.h>   /* definition of type realtype          */

#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <cmath>
#include <limits>
#include <vector>
#include <array>
#include <cstring>
#include <ctime>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <algorithm>

#include "constants.h"
#include "parameters.h"
#include "dynamic_array.h"
#include "h2_elspectrum_eqs.h"
#include "saving_data.h"
#include "h2_electron_cs_table.h"

#define MAX_TEXT_LINE_WIDTH 3350  // maximal size of the lines in the files in symbols,
#define SOURCE_NAME "h2_excitation_grb.cpp"

using namespace std;
const int VERBOSITY = 1;


void init_electron_spectra_mono(dynamic_array & init_data, const vector<double>& en_grid, 
	double electron_conc, double electron_energy);

void memory_freeing_up();
void init_electron_energy_grid(double max_electron_energy);
void init_time_intervals();

void simulations_monoenergetic(const string& data_path, const string& output_path, double conc_h_tot, double he_abund, double ioniz_fract,
	double pop_j0, double pop_j1, double electron_conc, double electron_energy);


static int f_elsp(realtype t, N_Vector y, N_Vector ydot, void* user_data) {
	static_cast<elspectra_evolution_data*>(user_data)->f(t, y, ydot);
	return (0);
}

//
// internal parameters used to save simulation data,
//
bool dust_is_presented;
int nb_of_time_moments, nb_of_equat, nb_of_el_energies, nb_lev_h2, nb_lev_hei, h2eq_nb, heieq_nb, physeq_nb;

double grain_radius_init, grain_nb_density, grain_material_density, grain_radius, dust_mass, gas_mass, dg_ratio;

energy_loss_data_unit enloss_rate, enloss_rate_aux, enloss_int;
double enloss_rate_h2_rot_pos, enloss_rate_h2_vibr_pos, energy_in_rovibr_levels;

double hei_excit_rate, h2_excit_rot_rate;
double hei_excit, h2_excit_rot;

// the array with initial values of variables,
double* initial_data;

vector<double> time_cloud_arr;      // in s
vector<double> electron_energies_grid, electron_energy_bin_size;  // in eV,

// array for saving the data on excitation of each of the states, 
array< electronic_excitation_data_unit, NB_EXC_ELECTRONIC_STATES> h2_state_data, h2_state_data_rates, h2_state_data_aux;

// Excitation and dissociation rates [cm-3 s-1], energy loss rate [eV cm-3 s-1], as a function of time
vector< array<electronic_excitation_data_unit, NB_EXC_ELECTRONIC_STATES> > h2_state_data_rate_arr;
vector< dynamic_array> h2_electr_excit_vstates_rate_arr, h2_vibr_excit_vstates_rate_arr;

// Number of excitations and dissociations [cm-3], energy loss [eV cm-3] during the time interval [0, t] as a function of time t,
vector< array<electronic_excitation_data_unit, NB_EXC_ELECTRONIC_STATES> > h2_state_data_arr;
vector< dynamic_array> h2_electr_excit_vstates_arr, h2_vibr_excit_vstates_arr;
vector< dynamic_array> h2_electr_excit_xlevels_arr, h2_vibr_excit_xlevels_arr;

// Energy loss rates in [eV cm-3 s-1], as a function of time
vector< energy_loss_data_unit > enloss_rate_arr;
vector<double> enloss_rate_h2_rot_arr_pos, enloss_rate_h2_vibr_arr_pos;

// Energy loss in [eV cm-3] during the time interval [0, t] as a function of time t,
vector< energy_loss_data_unit > enloss_int_arr;

// Energy locked in ro-vibrational levels of H2 [eV cm-3]
vector<double> energy_in_rovibr_levels_arr;

// Pure rotational excitations as a function of time, rates
vector<double> h2_excit_rot_rate_arr;

// Number of excitations in [cm-3] up to a given time, as a function of time
vector<double> h2_excit_rot_arr, hei_excit_arr;

// Physical parameters as a function of time,
vector<double> neutral_temp_arr, ion_temp_arr, dust_charge_arr;

// Electron spectrum[time nb][energy bin] in [cm-3], vector index - time moment nb, array index - energy bin nb 
vector<dynamic_array> el_spectrum_evol;
// Concentration[time nb][specimen nb], or [time nb][level nb]
vector<dynamic_array> specimen_conc_evol, h2_popdens_evol, h2_popdens_v_evol, hei_popul_dens_evol;  // in [cm-3]

//
// Parameters used only in GRB-H2 simulations
// Parameter[layer nb], at the fixed time (start of electron spectra simulations),
vector<double> dg_ratio_cloud_data, ioniz_cloud_data;

// Spectrum[layer nb][energy bin] in [cm-3 eV-1], vector index - layer nb, array index - energy bin nb (specimen nb, H2 level nb),
vector<dynamic_array> el_spectrum_init_data, specimen_conc_init_data;
vector<dynamic_array> h2_pop_dens_init_data;

//
// 02.12.2026 This project is devoted to calculating of the energy losses of fast electrons with fixed energy. 
// All implications to GRBs are removed to separate projects.
//

// path to the directory with data tables(spectroscopic data, collision rates and etc.):
// linux - "/disk4/nester/input_data/"
// windows - "C:/Users/Александр/Documents/input_data/"
int main()
{	
	char text_line[MAX_TEXT_LINE_WIDTH];
	int i, ji, nb_processors(6), nb(1), is_h2_pop_dens_init(0);

	double pop_j0, pop_j1, conc_h_tot, ioniz_fract;
	double x, electron_conc, he_abund;
	
	vector<double> electron_energy_arr;

	string fname, str;
	string data_path;    // path to the input_data folder with spectroscopic, collisional data and etc.
	string output_path;  // path to the folder where data of the current simulation must be saved,
	string sim_path;     // path to the folder with simulation data (GRB propagation results)

	stringstream ss;
	ifstream input;

	// Simulations with mono-energetic electron spectrum
	fname = "input_parameters_mono.txt";

	input.open(fname.c_str());
	if (!input) {
		cout << "Error in " << SOURCE_NAME << ": can't open file with data " << fname << endl;
		exit(1);
	}

	while (!input.eof())
	{
		do // comment lines are read:
			input.getline(text_line, MAX_TEXT_LINE_WIDTH);
		while (text_line[0] == '#');

		ss.clear();
		ss.str(text_line);
		ss >> nb_processors;

		do
			input.getline(text_line, MAX_TEXT_LINE_WIDTH);
		while (text_line[0] == '#');

		ss.clear();
		ss.str(text_line);
		ss >> data_path;

		// path to the directory for the output
		do
			input.getline(text_line, MAX_TEXT_LINE_WIDTH);
		while (text_line[0] == '#');

#ifdef __linux__
		// if path has not spaces:
		ss.clear();
		ss.str(text_line);
		ss >> output_path;
#else
		// path may have spaces (for linux does not work)
		output_path = text_line;
#endif

		// H nuclei total concentration, in [cm-3],
		do
			input.getline(text_line, MAX_TEXT_LINE_WIDTH);
		while (text_line[0] == '#');

		ss.clear();
		ss.str(text_line);
		ss >> conc_h_tot;

		// Helium abundance (only H2 and He are taken into account),
		do
			input.getline(text_line, MAX_TEXT_LINE_WIDTH);
		while (text_line[0] == '#');

		ss.clear();
		ss.str(text_line);
		ss >> he_abund;

		// Ionization fraction x_e, number density of electrons n_e = n_{H,tot} * x_e,
		do
			input.getline(text_line, MAX_TEXT_LINE_WIDTH);
		while (text_line[0] == '#');

		ss.clear();
		ss.str(text_line);
		ss >> ioniz_fract;

		// normalized populations of energy levels v = 0, j = 0 and j = 1, the sum is equal to 1.
		do
			input.getline(text_line, MAX_TEXT_LINE_WIDTH);
		while (text_line[0] == '#');

		ss.clear();
		ss.str(text_line);
		ss >> pop_j0 >> pop_j1;

		// electron concentration, in [cm-3]
		do
			input.getline(text_line, MAX_TEXT_LINE_WIDTH);
		while (text_line[0] == '#');

		ss.clear();
		ss.str(text_line);
		ss >> electron_conc;

		// Nb of electron energies to calculate:
		do
			input.getline(text_line, MAX_TEXT_LINE_WIDTH);
		while (text_line[0] == '#');

		ss.clear();
		ss.str(text_line);
		ss >> nb;

		// Electron energies, in [eV]
		do
			input.getline(text_line, MAX_TEXT_LINE_WIDTH);
		while (text_line[0] == '#');

		ss.clear();
		ss.str(text_line);

		electron_energy_arr.clear();
		for (i = 0; i < nb; i++) {
			ss >> x;
			electron_energy_arr.push_back(x);
		}
		input.close();
	}

#ifdef _OPENMP
	omp_set_num_threads(nb_processors);

#pragma omp parallel 
	{
#pragma omp master 
		{
			cout << "OpenMP is supported" << endl;
			cout << "Nb of threads: " << omp_get_num_threads() << endl;
		}
	}
#else
	cout << "No OpenMP" << endl;
#endif

	for (i = 0; i < nb; i++) {
		simulations_monoenergetic(data_path, output_path, conc_h_tot, he_abund, ioniz_fract, pop_j0, pop_j1, electron_conc, electron_energy_arr[i]);
	}

	//
	//
	// Cross section calculation
	//
	// please, check the saving directory,
	output_path = "C:/Users/Александр/Documents/Данные и графики/paper GRB Numerical model of fast electron energy deposition/python_scripts_ism/";
	data_path = "C:/Users/Александр/Documents/input_data/";

	ioniz_fract = 1.e-2;
	str = "1e-2";
	ji = 0;  // check initial J of H2 (0 or 1)
	//save_cross_section_table(output_path, data_path, ioniz_fract, THERMAL_EL_TEMPERATURE, ji, str);
	//calc_helium_lifetimes(output_path, data_path);
}


/*----------------------------------------------------------------------------------------------------------------------*/
//
/*----------------------------------------------------------------------------------------------------------------------*/

void memory_freeing_up()
{
	int i;
	if (VERBOSITY) {
		cout << "The memory is freeing up" << endl;
	}
	delete[] initial_data;

	enloss_rate.set_to_zero();
	enloss_rate_aux.set_to_zero();
	enloss_int.set_to_zero();

	enloss_rate_h2_rot_pos = enloss_rate_h2_vibr_pos = 0.;

	h2_excit_rot_rate = hei_excit_rate = 0.;
	h2_excit_rot = hei_excit = 0.;
	energy_in_rovibr_levels = 0.;

	for (i = 0; i < NB_EXC_ELECTRONIC_STATES; i++) {
		h2_state_data[i].set_to_zero();
		h2_state_data_rates[i].set_to_zero();
		h2_state_data_aux[i].set_to_zero();
	}

	h2_state_data_rate_arr.clear();
	h2_electr_excit_vstates_rate_arr.clear();
	h2_vibr_excit_vstates_rate_arr.clear();

	h2_state_data_arr.clear();
	h2_electr_excit_vstates_arr.clear();
	h2_vibr_excit_vstates_arr.clear();

	h2_electr_excit_xlevels_arr.clear(); 
	h2_vibr_excit_xlevels_arr.clear();

	enloss_rate_arr.clear();
	enloss_rate_h2_rot_arr_pos.clear();
	enloss_rate_h2_vibr_arr_pos.clear();

	enloss_int_arr.clear(); 
	energy_in_rovibr_levels_arr.clear();

	h2_excit_rot_rate_arr.clear();
	h2_excit_rot_arr.clear();
	hei_excit_arr.clear();

	neutral_temp_arr.clear();
	ion_temp_arr.clear();
	dust_charge_arr.clear();

	dg_ratio_cloud_data.clear(); 
	ioniz_cloud_data.clear();

	el_spectrum_init_data.clear();
	specimen_conc_init_data.clear();
	h2_pop_dens_init_data.clear();

	el_spectrum_evol.clear();
	specimen_conc_evol.clear(); 
	h2_popdens_evol.clear(); 
	h2_popdens_v_evol.clear(); 
	hei_popul_dens_evol.clear();
}


// Initialization of the grid for electron energies,
// there IS NO interval for electrons with high energy (E > max_el_energy)
// there IS interval for electrons with low energy [0, min energy], min_energy must be < any excitation process threshold
void init_electron_energy_grid(double max_electron_energy)
{
	int i, k, nb_bins;
	double x, y;

	electron_energies_grid.clear();
	electron_energy_bin_size.clear();

	x = pow(10., 1. / NB_OF_BINS_PER_ORDER_EL);
	nb_bins = (int)(1. / (x - 1.)) + 1;

	// equal energy intervals in energy range [0, E_fixed],
	y = ELECTRON_ENERGY_FIXED / nb_bins;
	for (i = 0; i < nb_bins; i++) {
		electron_energies_grid.push_back(i * y);
	}
	electron_energies_grid.push_back(ELECTRON_ENERGY_FIXED);

	// two extra intervals are added at the end,
	k = (int)(NB_OF_BINS_PER_ORDER_EL * log10((double)max_electron_energy / ELECTRON_ENERGY_FIXED)) + 2;
	for (i = 0; i < k; i++) {
		electron_energies_grid.push_back(electron_energies_grid.back() * x);
	}

	for (i = 0; i < (int)electron_energies_grid.size() - 1; i++) {
		y = electron_energies_grid[i + 1] - electron_energies_grid[i];
		electron_energy_bin_size.push_back(y);
	}
	nb_of_el_energies = (int)electron_energies_grid.size() - 1;
}


// Note, the time grid is important in integration n(t) dt
void init_time_intervals()
{
	int i;
	double x;

	// Initialization of time grid,
	time_cloud_arr.clear();
	time_cloud_arr.push_back(0.);
	time_cloud_arr.push_back(MIN_MODEL_TIME);

	x = pow(10., 1. / NB_OF_BINS_PER_ORDER_TIME);

	for (i = 0; time_cloud_arr.back() < MAX_MODEL_TIME; i++) {
		time_cloud_arr.push_back(time_cloud_arr.back() * x);
	}
	nb_of_time_moments = (int)time_cloud_arr.size();
}


// A. Nesterenok,
// "Numerical model of fast electron energy deposition in interstellar molecular gas", Astrophysics & Space Science 371, p. 69 (2026)
void simulations_monoenergetic(const string& data_path, const string& output_path, double conc_h_tot, double he_abund, double ioniz_fract, 
	double pop_j0, double pop_j1, double electron_conc, double electron_energy)
{
	bool must_be_saved;
	int i, k, time_nb, step_nb, flag;
	long int nb_steps_tot;

	double x1, x2, rel_tol, dt, model_time, model_time_aux, model_time_aux_prev, model_time_step, model_time_out;

	stringstream ss;
	string output_path_2;

	stringstream linux_out_fname;
	ofstream linux_out;
	streambuf* orig_cout;

	time_t timer;
	char* ctime_str;

	// the class containing data used by solver,
	elspectra_evolution_data* user_data;

	// directory name for saving the data on the specific electron energy,
	i = (int) log10(conc_h_tot);
	k = rounding(conc_h_tot / pow(10., i));
	
	ss.clear();
	ss.str("");
	ss << output_path << "nh_" << k << "e" << i << "_";

	i = rounding(electron_energy);
	ss << i << "ev" << "/";

	// full path of the saving directory,
	output_path_2 = ss.str();

#ifdef __linux__
	linux_out_fname.str("");
	linux_out_fname << output_path_2;
	linux_out_fname << "out";
	linux_out_fname << "_screen";
	linux_out_fname << ".txt";
	// linux_out_fname.str("/dev/null");

	//ofstream outerr(lin_out.str().c_str(), ios::app);
	//streambuf* orig_cerr = cerr.rdbuf(); // original cerr;
	//cerr.rdbuf(outerr.rdbuf());

	linux_out.open(linux_out_fname.str().c_str(), ios::app);
	orig_cout = cout.rdbuf();
	cout.rdbuf(linux_out.rdbuf());
#endif

	timer = time(NULL);
	ctime_str = ctime(&timer);

	cout << scientific;
	cout.precision(3);

	cout << ctime_str << endl
		<< "Start of the simulations of the evolution of electron spectra" << endl
		<< "Initialization of the data..." << endl;

	memory_freeing_up();
	init_time_intervals();
	init_electron_energy_grid(electron_energy);

	dynamic_array el_spectrum(nb_of_el_energies);
	init_electron_spectra_mono(el_spectrum, electron_energies_grid, electron_conc, electron_energy);

	user_data
		= new elspectra_evolution_data(data_path, output_path, conc_h_tot, ioniz_fract, electron_energies_grid, VERBOSITY);

	nb_of_equat = user_data->get_nb_of_equat();
	nb_lev_h2 = user_data->get_nb_of_h2_lev();
	nb_lev_hei = user_data->get_nb_of_hei_lev();

	h2eq_nb = user_data->get_h2eq_nb();
	heieq_nb = user_data->get_heieq_nb();
	physeq_nb = user_data->get_physeq_nb();

	initial_data = new double[nb_of_equat];
	memset(initial_data, 0, nb_of_equat * sizeof(double));

	for (i = 0; i < nb_of_el_energies; i++) {
		// the number of electrons in the interval:
		initial_data[i] = el_spectrum.arr[i] * user_data->get_electron_energy_bin(i);
	}

	// Gas constituents are H2 and He,
	// Note: the fast electrons are not taken into account here, 
	// the concentration of electrons is equal to thermal electrons + secondary electrons
	initial_data[nb_of_el_energies + EL_NB] = conc_h_tot * ioniz_fract;  
	initial_data[nb_of_el_energies + H2_NB] = 0.5 * conc_h_tot * (1. - ioniz_fract); // initial ionization fraction is taken into account
	initial_data[nb_of_el_energies + H2_P_NB] = 0.5 * conc_h_tot * ioniz_fract;
	initial_data[nb_of_el_energies + HE_NB] = he_abund * conc_h_tot;

	// the initial distribution of energy level populations is postulated, [cm-3]	
	initial_data[h2eq_nb] = initial_data[nb_of_el_energies + H2_NB] * pop_j0;
	initial_data[h2eq_nb + 1] = initial_data[nb_of_el_energies + H2_NB] * pop_j1;

	// the initial distribution of HeI levels,
	initial_data[heieq_nb] = initial_data[nb_of_el_energies + HE_NB];

	// Initial gas/dust temperature, in K
	initial_data[physeq_nb] = initial_data[physeq_nb + 1] = THERMAL_NEUTRAL_TEMPERATURE;

	// Dust charge
	initial_data[physeq_nb + 2] = 0.;

	dust_is_presented = false;
	grain_radius = 0.;
	grain_nb_density = 0.;
	dg_ratio = 0.;

	user_data->set_dust_parameters(dust_is_presented, grain_radius, grain_nb_density);
	save_model_parameters_mono(output_path_2, conc_h_tot, pop_j0, pop_j1, ioniz_fract, he_abund, electron_conc, electron_energy);

	//
	// Simulations
	//

	model_time_aux = model_time = 0.;

	// Auxiliary arrays, 
	// the arrays are initialized by zeros in the class constructor,
	dynamic_array specimen_conc(NB_OF_CHEM_SPECIES), h2_popul_dens(nb_lev_h2), hei_popul_dens(nb_lev_hei), h2_pop_v(MAX_NB_H2_VSTATES_X1SG);

	dynamic_array h2_electr_excit_vstates(MAX_NB_H2_VSTATES_X1SG), h2_electr_excit_vstates_rates(MAX_NB_H2_VSTATES_X1SG),
		h2_electr_excit_vstates_aux(MAX_NB_H2_VSTATES_X1SG);

	dynamic_array h2_vibr_excit_vstates(MAX_NB_H2_VSTATES_X1SG), h2_vibr_excit_vstates_rates(MAX_NB_H2_VSTATES_X1SG),
		h2_vibr_excit_vstates_aux(MAX_NB_H2_VSTATES_X1SG);

	dynamic_array h2_electr_excit_xlevels(MAX_NB_H2_ROVIBR_X1SG), h2_electr_excit_xlevels_rates(MAX_NB_H2_ROVIBR_X1SG),
		h2_electr_excit_xlevels_aux(MAX_NB_H2_ROVIBR_X1SG);

	dynamic_array h2_vibr_excit_xlevels(MAX_NB_H2_ROVIBR_X1SG), h2_vibr_excit_xlevels_rates(MAX_NB_H2_ROVIBR_X1SG),
		h2_vibr_excit_xlevels_aux(MAX_NB_H2_ROVIBR_X1SG);

	// vectors used by solver SUNDIALS CVODE
	N_Vector y, ydot, abs_tol;

	SUNMatrix A;
	SUNLinearSolver LS;
	void* cvode_mem;

	y = N_VNew_Serial(nb_of_equat);
	ydot = N_VNew_Serial(nb_of_equat);
	abs_tol = N_VNew_Serial(nb_of_equat);

	// Initialization of initial values of variables,
	for (i = 0; i < nb_of_equat; i++) {
		NV_Ith_S(y, i) = initial_data[i];
	}

	// Initialization for tolerances:
	rel_tol = REL_ERROR_SOLVER;
	user_data->set_tolerances(abs_tol);

	// Call CVodeCreate to create the solver memory and specify the Backward Differentiation Formula and the use of a Newton iteration 
	cvode_mem = CVodeCreate(CV_BDF);

	// Call CVodeInit to initialize the integrator memory and specify the user's right hand side function in y'=f(t,y), 
	// the initial time t0, and the initial dependent variable vector y;
	// y is not defined yet,
	flag = CVodeInit(cvode_mem, f_elsp, model_time, y);

	// Call CVodeSVtolerances to specify the scalar tolerances:
	flag = CVodeSVtolerances(cvode_mem, rel_tol, abs_tol);

	// The maximal number of steps between simulation stops;
	flag = CVodeSetMaxNumSteps(cvode_mem, 10000);

	// specifies the maximum number of error test failures permitted in attempting one step:
	flag = CVodeSetMaxErrTestFails(cvode_mem, MAX_ERR_TEST_FAILS_SOLVER); // default value is 7; 
	flag = CVodeSetMaxConvFails(cvode_mem, MAX_CONV_FAILS_SOLVER); // default value is 10;

	// Create dense SUNMatrix for use in linear solves 
	A = SUNDenseMatrix(nb_of_equat, nb_of_equat);

	// Create dense SUNLinearSolver object for use by CVode 
	//LS = SUNDenseLinearSolver(y, A);
	LS = SUNLinSol_Dense(y, A);

	// Call CVDlsSetLinearSolver to attach the matrix and linear solver to CVode 
	//flag = CVDlsSetLinearSolver(cvode_mem, LS, A);
	flag = CVodeSetLinearSolver(cvode_mem, LS, A);

	// The function attaches the user data block to the solver;
	flag = CVodeSetUserData(cvode_mem, user_data);

	// restart of the solver with new values of initial conditions,
	// flag = CVodeReInit(cvode_mem, model_time, y);

	//
	// for initial time moment:
	for (i = 0; i < nb_of_el_energies; i++) {
		el_spectrum.arr[i] = NV_Ith_S(y, i);  // number of electrons in the energy interval (is not divided by energy bin),
	}
	el_spectrum_evol.push_back(el_spectrum);

	for (i = 0; i < NB_OF_CHEM_SPECIES; i++) {
		specimen_conc.arr[i] = NV_Ith_S(y, nb_of_el_energies + i);
	}
	specimen_conc_evol.push_back(specimen_conc);

	for (i = 0; i < nb_lev_h2; i++) {
		h2_popul_dens.arr[i] = NV_Ith_S(y, h2eq_nb + i);
	}
	h2_popdens_evol.push_back(h2_popul_dens);

	memset(h2_pop_v.arr, 0, MAX_NB_H2_VSTATES_X1SG * sizeof(double));
	for (i = 0; i < nb_lev_h2; i++) {
		k = user_data->get_vibr_nb_h2(i);
		if (k >= 0) {
			h2_pop_v.arr[k] += NV_Ith_S(y, h2eq_nb + i);
		}
	}
	h2_popdens_v_evol.push_back(h2_pop_v);

	for (i = 0; i < nb_lev_hei; i++) {
		hei_popul_dens.arr[i] = NV_Ith_S(y, heieq_nb + i);
	}
	hei_popul_dens_evol.push_back(hei_popul_dens);

	//
	// update the members of user_data class,
	f_elsp(model_time, y, ydot, (void*)user_data);

	user_data->get_el_energy_losses(enloss_rate, enloss_rate_h2_rot_pos, enloss_rate_h2_vibr_pos);
	user_data->get_h2_state_data(h2_state_data_rates);

	user_data->get_h2_excitation_rates(h2_electr_excit_vstates_rates, h2_vibr_excit_vstates_rates, h2_excit_rot_rate, hei_excit_rate);
	user_data->get_h2_excitation_rates(h2_electr_excit_xlevels_rates, h2_vibr_excit_xlevels_rates);

	energy_in_rovibr_levels = user_data->get_energy_h2_rovibr(y);

	// Energy loss rates
	enloss_rate_arr.push_back(enloss_rate);
	enloss_rate_h2_rot_arr_pos.push_back(enloss_rate_h2_rot_pos);
	enloss_rate_h2_vibr_arr_pos.push_back(enloss_rate_h2_vibr_pos);

	// Energy losses, time-integrated - check that all variables at this step are set to zero,
	enloss_int_arr.push_back(enloss_int);
	
	// Excitation,
	h2_excit_rot_rate_arr.push_back(h2_excit_rot_rate);
	h2_excit_rot_arr.push_back(h2_excit_rot);
	hei_excit_arr.push_back(hei_excit);

	// H2 data
	h2_state_data_rate_arr.push_back(h2_state_data_rates);
	h2_electr_excit_vstates_rate_arr.push_back(h2_electr_excit_vstates_rates);
	h2_vibr_excit_vstates_rate_arr.push_back(h2_vibr_excit_vstates_rates);

	h2_state_data_arr.push_back(h2_state_data);
	h2_electr_excit_vstates_arr.push_back(h2_electr_excit_vstates);
	h2_vibr_excit_vstates_arr.push_back(h2_vibr_excit_vstates);

	// only time-integrated data in this case is stored:
	h2_electr_excit_xlevels_arr.push_back(h2_electr_excit_xlevels);
	h2_vibr_excit_xlevels_arr.push_back(h2_vibr_excit_xlevels);

	energy_in_rovibr_levels_arr.push_back(energy_in_rovibr_levels);
	
	// Physical parameters
	neutral_temp_arr.push_back(NV_Ith_S(y, physeq_nb));
	ion_temp_arr.push_back(NV_Ith_S(y, physeq_nb + 1));
	dust_charge_arr.push_back(NV_Ith_S(y, physeq_nb + 2) * grain_nb_density);  // dust charge per cm3

	// Start of the simulations: 
	cout << left << "Initialization step time (s): " << setw(12) << (int)(time(NULL) - timer) << endl
		<< "Starting simulations..." << endl;
	timer = time(NULL);

	if (VERBOSITY) {
		cout << left << setw(12) << "Model time is shown..." << endl;
	}

	time_nb = 1;
	// there is integration of the parameters over the time, this time step must be sufficiently small, 
	model_time_step = 1.;

	while (model_time < time_cloud_arr.back())
	{
		flag = CV_SUCCESS;
		must_be_saved = false;
		model_time_aux_prev = model_time_aux;

		if (model_time < time_cloud_arr[time_nb])
		{
			step_nb = 0;
			model_time_out = model_time + model_time_step;  // ?

			while (step_nb < MAX_NB_STEPS && flag == CV_SUCCESS && model_time < model_time_out)
			{
				// actual model time is stored in cvode_mem, 
				flag = CVode(cvode_mem, model_time_out, y, &model_time, CV_ONE_STEP);  // CV_NORMAL or CV_ONE_STEP	
				step_nb++;
			}
		}

		if (flag == CV_SUCCESS) {
			if (model_time > time_cloud_arr[time_nb]) {
				// step back to the time grid value, updating model time,
				flag = CVodeGetDky(cvode_mem, time_cloud_arr[time_nb], 0, y);
				model_time_aux = time_cloud_arr[time_nb];

				must_be_saved = true;
				time_nb++;

				if (flag != CV_SUCCESS) {
					cout << "Error in CVodeGetDky() " << flag << endl;
				}
			}
			else {
				model_time_aux = model_time;
			}

			// update the members of user_data class,
			f_elsp(model_time_aux, y, ydot, user_data);

			// Note the factor 0.5,
			dt = 0.5 * (model_time_aux - model_time_aux_prev);

			// Energy losses, 
			enloss_rate_aux = enloss_rate;

			user_data->get_el_energy_losses(enloss_rate, enloss_rate_h2_rot_pos, enloss_rate_h2_vibr_pos);

			enloss_int.rot += (enloss_rate_aux.rot + enloss_rate.rot) * dt;
			enloss_int.vibr += (enloss_rate_aux.vibr + enloss_rate.vibr) * dt;
			enloss_int.vibr_01 += (enloss_rate_aux.vibr_01 + enloss_rate.vibr_01) * dt;
			enloss_int.ioniz += (enloss_rate_aux.ioniz + enloss_rate.ioniz) * dt;
			enloss_int.hei += (enloss_rate_aux.hei + enloss_rate.hei) * dt;
		
			// contribute to thermal heating
			enloss_int.mt += (enloss_rate_aux.mt + enloss_rate.mt) * dt;
			enloss_int.coulomb += (enloss_rate_aux.coulomb + enloss_rate.coulomb) * dt;
			enloss_int.neutral_coll_heating += (enloss_rate_aux.neutral_coll_heating + enloss_rate.neutral_coll_heating) * dt;

			// H2 state data
			for (i = 0; i < NB_EXC_ELECTRONIC_STATES; i++) {
				h2_state_data_aux[i] = h2_state_data_rates[i];
			}
			
			user_data->get_h2_state_data(h2_state_data_rates);

			for (i = 0; i < NB_EXC_ELECTRONIC_STATES; i++) {
				h2_state_data[i].excit += (h2_state_data_aux[i].excit + h2_state_data_rates[i].excit) * dt;
				h2_state_data[i].direct_diss += (h2_state_data_aux[i].direct_diss + h2_state_data_rates[i].direct_diss) * dt;
				h2_state_data[i].twostep_diss += (h2_state_data_aux[i].twostep_diss + h2_state_data_rates[i].twostep_diss) * dt;
				h2_state_data[i].diss_heat_input += (h2_state_data_aux[i].diss_heat_input + h2_state_data_rates[i].diss_heat_input) * dt;
				h2_state_data[i].enloss_excit += (h2_state_data_aux[i].enloss_excit + h2_state_data_rates[i].enloss_excit) * dt;
				h2_state_data[i].enloss_direct_diss += (h2_state_data_aux[i].enloss_direct_diss + h2_state_data_rates[i].enloss_direct_diss) * dt;
			}

			// Excitation rates,
			for (i = 0; i < MAX_NB_H2_VSTATES_X1SG; i++) {
				h2_electr_excit_vstates_aux.arr[i] = h2_electr_excit_vstates_rates.arr[i];
				h2_vibr_excit_vstates_aux.arr[i] = h2_vibr_excit_vstates_rates.arr[i];

			}
			x1 = h2_excit_rot_rate;
			x2 = hei_excit_rate;

			user_data->get_h2_excitation_rates(h2_electr_excit_vstates_rates, h2_vibr_excit_vstates_rates, h2_excit_rot_rate, hei_excit_rate);
			
			for (i = 0; i < MAX_NB_H2_VSTATES_X1SG; i++) {
				h2_electr_excit_vstates.arr[i] += (h2_electr_excit_vstates_aux.arr[i] + h2_electr_excit_vstates_rates.arr[i]) *dt;
				h2_vibr_excit_vstates.arr[i] += (h2_vibr_excit_vstates_aux.arr[i] + h2_vibr_excit_vstates_rates.arr[i]) *dt;
			}
			h2_excit_rot += (x1 + h2_excit_rot_rate) * dt;
			hei_excit += (x2 + hei_excit_rate) * dt;

			//
			for (i = 0; i < MAX_NB_H2_ROVIBR_X1SG; i++) {
				h2_electr_excit_xlevels_aux.arr[i] = h2_electr_excit_xlevels_rates.arr[i];
				h2_vibr_excit_xlevels_aux.arr[i] = h2_vibr_excit_xlevels_rates.arr[i];

			}

			user_data->get_h2_excitation_rates(h2_electr_excit_xlevels_rates, h2_vibr_excit_xlevels_rates);

			for (i = 0; i < MAX_NB_H2_ROVIBR_X1SG; i++) {
				h2_electr_excit_xlevels.arr[i] += (h2_electr_excit_xlevels_aux.arr[i] + h2_electr_excit_xlevels_rates.arr[i]) * dt;
				h2_vibr_excit_xlevels.arr[i] += (h2_vibr_excit_xlevels_aux.arr[i] + h2_vibr_excit_xlevels_rates.arr[i]) * dt;
			}

			flag = CVodeGetNumSteps(cvode_mem, &nb_steps_tot);

			if (VERBOSITY) {
				cout.precision(2);
				cout << left << setw(12) << model_time_aux << endl;
			}

			// saving data,
			if (must_be_saved) {
				for (i = 0; i < nb_of_el_energies; i++) {
					el_spectrum.arr[i] = NV_Ith_S(y, i);  // number of electrons in the energy interval (is not divided by energy bin),
				}
				el_spectrum_evol.push_back(el_spectrum);

				for (i = 0; i < NB_OF_CHEM_SPECIES; i++) {
					specimen_conc.arr[i] = NV_Ith_S(y, nb_of_el_energies + i);
				}
				specimen_conc_evol.push_back(specimen_conc);

				for (i = 0; i < nb_lev_h2; i++) {
					h2_popul_dens.arr[i] = NV_Ith_S(y, h2eq_nb + i);
				}
				h2_popdens_evol.push_back(h2_popul_dens);

				memset(h2_pop_v.arr, 0, MAX_NB_H2_VSTATES_X1SG * sizeof(double));
				for (i = 0; i < nb_lev_h2; i++) {
					k = user_data->get_vibr_nb_h2(i);
					if (k >= 0) {
						h2_pop_v.arr[k] += NV_Ith_S(y, h2eq_nb + i);
					}
				}
				h2_popdens_v_evol.push_back(h2_pop_v);

				for (i = 0; i < nb_lev_hei; i++) {
					hei_popul_dens.arr[i] = NV_Ith_S(y, heieq_nb + i);
				}
				hei_popul_dens_evol.push_back(hei_popul_dens);

				// Energy losses, rates
				enloss_rate_arr.push_back(enloss_rate);
				enloss_rate_h2_rot_arr_pos.push_back(enloss_rate_h2_rot_pos);
				enloss_rate_h2_vibr_arr_pos.push_back(enloss_rate_h2_vibr_pos);

				// Energy losses, time-integrated,
				enloss_int_arr.push_back(enloss_int);

				// H2 data
				h2_state_data_rate_arr.push_back(h2_state_data_rates);
				h2_electr_excit_vstates_rate_arr.push_back(h2_electr_excit_vstates_rates);
				h2_vibr_excit_vstates_rate_arr.push_back(h2_vibr_excit_vstates_rates);

				h2_state_data_arr.push_back(h2_state_data);
				h2_electr_excit_vstates_arr.push_back(h2_electr_excit_vstates);
				h2_vibr_excit_vstates_arr.push_back(h2_vibr_excit_vstates);

				// only time-integrated data in this case is stored:
				h2_electr_excit_xlevels_arr.push_back(h2_electr_excit_xlevels);
				h2_vibr_excit_xlevels_arr.push_back(h2_vibr_excit_xlevels);

				energy_in_rovibr_levels = user_data->get_energy_h2_rovibr(y);
				energy_in_rovibr_levels_arr.push_back(energy_in_rovibr_levels);

				// Excitations, rates and time-integrated
				h2_excit_rot_rate_arr.push_back(h2_excit_rot_rate);
				h2_excit_rot_arr.push_back(h2_excit_rot);
				hei_excit_arr.push_back(hei_excit);

				neutral_temp_arr.push_back(NV_Ith_S(y, physeq_nb));
				ion_temp_arr.push_back(NV_Ith_S(y, physeq_nb + 1));
				dust_charge_arr.push_back(NV_Ith_S(y, physeq_nb + 2) * grain_nb_density);  // dust charge per cm3

				save_electron_spectrum_evolution(output_path_2, electron_energies_grid, electron_energy_bin_size, time_cloud_arr, el_spectrum_evol, conc_h_tot);

				save_specimen_conc_evolution(output_path_2, time_cloud_arr, specimen_conc_evol, conc_h_tot);

				// ?
				save_h2_populations_evolution(output_path_2, time_cloud_arr, h2_popdens_evol, conc_h_tot, nb_lev_h2);
				save_h2_vibr_populations_evolution(output_path_2, time_cloud_arr, h2_popdens_v_evol, conc_h_tot, nb_lev_h2);
				save_hei_populations_evolution(output_path_2, time_cloud_arr, hei_popul_dens_evol, conc_h_tot, nb_lev_hei);

				save_electron_energy_loss_rates(output_path_2, conc_h_tot, time_cloud_arr,
					enloss_rate_arr,
					enloss_rate_h2_rot_arr_pos,
					enloss_rate_h2_vibr_arr_pos,
					h2_state_data_rate_arr);

				save_electron_energy_losses(output_path_2, conc_h_tot, time_cloud_arr,
					enloss_int_arr,
					h2_state_data_arr);

				// Saving H2 electronic excitation data
				save_electronic_states_excit_rates(output_path_2, conc_h_tot, time_cloud_arr, h2_state_data_rate_arr);

				// Saving H2 vibrational excitation data
				save_vibrational_states_excit_rates(output_path_2, conc_h_tot, time_cloud_arr, h2_electr_excit_vstates_rate_arr, h2_vibr_excit_vstates_rate_arr,
					h2_excit_rot_rate_arr);
			}
		}
		else {
			cout << "Some unexpected error has been occurred: " << flag << endl;
			break;
		}
	}
	cout << left << "Total calculation time (s): " << setw(12) << (int)(time(NULL) - timer) << endl;

	N_VDestroy(y);
	N_VDestroy(ydot);
	N_VDestroy(abs_tol);

	// Free integrator memory
	CVodeFree(&cvode_mem);

	// Free the linear solver memory
	SUNLinSolFree(LS);

	// Free the matrix memory
	SUNMatDestroy(A);

	save_output_parameters_mono(output_path, conc_h_tot, pop_j0, pop_j1, electron_conc, electron_energy,
		specimen_conc_evol,
		enloss_int_arr,
		h2_state_data_arr,
		h2_electr_excit_vstates_arr,
		h2_vibr_excit_vstates_arr,
		h2_excit_rot_arr,
		hei_excit_arr, 
		energy_in_rovibr_levels_arr);

	save_output_excitation_yields(output_path, conc_h_tot, pop_j0, pop_j1, electron_conc, electron_energy,
		h2_electr_excit_xlevels_arr, h2_vibr_excit_xlevels_arr);
}


// for mono-energetic spectrum simulations,
// concentration in [cm-3], energy in [eV], return spectrum of electrons [cm-3 eV-1]
void init_electron_spectra_mono(dynamic_array& init_spectrum, const vector<double>& en_grid,
	double electron_conc, double electron_energy)
{
	int i;
	double e1, e2, w1, w2;

	// the interval that contains the electron energy is [i, i+1],
	for (i = 0; i < (int)en_grid.size(); i++) {
		if (en_grid[i] * (1. - 1.e-9) > electron_energy) {
			i--;
			break;
		}
	}

	// in the case when test energy is very high,
	if (i == (int)en_grid.size()) {
		i = (int)en_grid.size() - 2;
	}
	memset(init_spectrum.arr, 0, init_spectrum.dim * sizeof(double));

	if (i == (int)en_grid.size() - 2) {
		init_spectrum.arr[i] = electron_conc / (en_grid[i + 1] - en_grid[i]);
	}
	else {
		if (electron_energy > 0.5 * (en_grid[i + 1] + en_grid[i])) {
			e1 = 0.5 * (en_grid[i + 1] + en_grid[i]);
			e2 = 0.5 * (en_grid[i + 2] + en_grid[i + 1]);
			
			w1 = (e2 - electron_energy) / (e2 - e1);
			w2 = 1. - w1;

			init_spectrum.arr[i] = w1 * electron_conc / (en_grid[i + 1] - en_grid[i]);
			init_spectrum.arr[i + 1] = w2 * electron_conc / (en_grid[i + 2] - en_grid[i + 1]);
		}
		else {
			e1 = 0.5 * (en_grid[i] + en_grid[i - 1]);
			e2 = 0.5 * (en_grid[i + 1] + en_grid[i]);
			
			w1 = (e2 - electron_energy) / (e2 - e1);
			w2 = 1. - w1;

			init_spectrum.arr[i - 1] = w1 * electron_conc / (en_grid[i] - en_grid[i - 1]);
			init_spectrum.arr[i] = w2 * electron_conc / (en_grid[i + 1] - en_grid[i]);
		}
	}
}

