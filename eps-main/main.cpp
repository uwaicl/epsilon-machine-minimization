// Waterloo Algebraic Intelligence and Computation Lab
// Director: Prof. Chrystopher L. Nehaniv    
//
// Written by MITACS Intern Hanna Derets
// 2021

#include "std_lib.hpp"
#include "epsilon_machine.hpp"
#include "set_of_eps_machines.hpp"
#include "eps_analysis.hpp"

string subdir = "";
bool silent = true;

void check_output_directories(filesystem::path out_dir, filesystem::path eps_lib) {
	if (!filesystem::directory_entry(out_dir).exists())
	{
		filesystem::create_directories(out_dir);
	}
	if (!filesystem::directory_entry(eps_lib).exists()) {
		filesystem::create_directories(eps_lib);
	}
};

int main(int argc, char* argv[]) {

	srand(time(0));

	map<string, int> int_identifier = {
		{"", -2},
		{"\\n", -1},
		{"InputDir", 1},
		{"OutputDir", 2},
		{"EpsLibDir", 3},
		{"Build", 4},
		{"Minimize", 5},
		{"Distance", 6},
		{"DistanceDiffSets", 7},
		{"Likelihood", 8},
		{"Microstates", 9},
		{"Message", 10},
		{"Dendrogram", 11},
		{"#", 12}
	};
#ifdef _WIN32
	subdir = "\\";
#else 
	subdir = "//";
#endif

	if (argc == 1) {
		cout << "Error: Command file missing."; exit(0);
	}

	ifstream cmd_file; string cmd_path;
	filesystem::path input_dir, cur_input, sequences_input;
	filesystem::path output_dir = filesystem::current_path(); output_dir.concat(subdir + "EPSILON_ANALYSIS");
	filesystem::path eps_lib_dir = filesystem::current_path(); eps_lib_dir.concat(subdir + "EPSILON_MACHINE_LIB");
	//
	string cur_dir, name_of_the_machine_set, name_of_the_seq_set, eq_condition, dist_type, seq_dir, message_mode, diff_sets_name, matching_by, format;
	set_of_machines eps_set;
	vector<set_of_machines> vect_of_sets;
	int L = 0, l = 0, num_of_deltas;
	double delta_t = 0, observation_interval = 0;
	bool make_dot = 0, make_gap = 0, make_lookup = 0, lk_csv = 0, lk_json = 1, lk_seq_json = 0, lk_rank_penalized = 0;
	int sets_num = 0;
	deque<double>deltas;
	//

	if ((string)(argv[1]) == "testall") {
		cout << "Testing started." << endl;
		cmd_path = filesystem::current_path().parent_path().string() + subdir + "test" + subdir + "test_command";
		input_dir = filesystem::current_path().parent_path(); input_dir.concat(subdir + "test");
		output_dir = filesystem::current_path().parent_path(); output_dir.concat(subdir + "test" + subdir + "test_output" + subdir + "EPSILON_ANALYSIS");
		eps_lib_dir = filesystem::current_path().parent_path(); eps_lib_dir.concat(subdir + "test" + subdir + "test_output" + subdir + "EPSILON_MACHINE_LIB");
	}
	else if (argv[1][0] == '/' || argv[1][1] == ':') cmd_path = argv[1];
	else cmd_path = filesystem::current_path().string() + subdir + argv[1];

	cmd_file.open(cmd_path);

	if (!cmd_file.is_open()) {
		cout << "Error: The command file cannot be opened." << endl;
		exit(0);
	}

	while (!cmd_file.eof()) {
		string command; cmd_file >> command;
		//cout << command << endl;
		if (!command.empty() && command[0] == '#') command = "#";
		switch (int_identifier[command]) {
		case -2: // empty line
			break;
		case -1: // new line character
			break;
		case 1: // input dir
			cmd_file >> input_dir;
			if (!filesystem::directory_entry(input_dir).exists()) {
				cout << "Error: Input data directory doesn't exist." << endl; return(0);
			}
			break;
		case 2: // output dir
			cmd_file >> output_dir;
			break;
		case 3: // eps lib dir
			cmd_file >> eps_lib_dir;
			break;
		case 4: // build
			if (!silent) cout << "Processing the \"Build\" command. ";
			check_output_directories(output_dir, eps_lib_dir);
			cmd_file >> cur_dir >> name_of_the_machine_set >> L >> make_dot >> make_gap >> make_lookup;
			cur_input = input_dir;
			cur_input.concat(subdir + cur_dir);
			if (!filesystem::directory_entry(cur_input).exists()) {
				cout << "Error: Input data directory doesn't exist." << endl; return(0);
			}
			if (L <= 0) {
				cout << "Error: History length of epsilon machine must be positive integer number." << endl; return(0);
			}
			eps_set.build(cur_input, eps_lib_dir, output_dir, name_of_the_machine_set, L, make_dot, make_gap, make_lookup);
			if (!silent) cout << "Built." << endl;
			break;
		case 5: // minimize
			if (!silent) cout << "Processing the \"Minimize\" command. ";
			check_output_directories(output_dir, eps_lib_dir);
			cmd_file >> cur_dir >> name_of_the_machine_set >> L >> l >> delta_t >> eq_condition >> make_dot >> make_gap >> make_lookup;
			cur_input = input_dir;
			cur_input.concat(subdir + cur_dir);
			if (!filesystem::directory_entry(cur_input).exists()) {
				cout << "Error: Input data directory doesn't exist" << endl; return(0);
			}
			if (l <= 0) {
				cout << "Error: Length of future for epsilon machine minimization must be positive integer number." << endl; return(0);
			}
			if (delta_t < 0 || delta_t>1) {
				cout << "Error: Threshold delta for epsilon machine minimization must be real number in range [0..1]." << endl; return(0);
			}
			eps_set.build(cur_input, eps_lib_dir, output_dir, name_of_the_machine_set, L);
			if (!silent) cout << "Built." << endl;
			eps_set.minimize(l, delta_t, eq_condition, make_dot, make_gap, make_lookup);
			if (!silent) cout << "Minimized." << endl;
			break;
		case 6: // distance
			if (!silent) cout << "Processing the \"Distance\" command. ";
			check_output_directories(output_dir, eps_lib_dir);
			cmd_file >> dist_type >> cur_dir >> name_of_the_machine_set >> L >> l >> delta_t >> eq_condition;
			cur_input = input_dir;
			cur_input.concat(subdir + cur_dir);
			if (!filesystem::directory_entry(cur_input).exists()) {
				cout << "Error: Input data directory doesn't exist" << endl; return(0);
			}
			if (L <= 0) {
				cout << "Error: History length of epsilon machine must be positive integer number." << endl; return(0);
			}
			if (l < 0) {
				cout << "Error: Length of future for epsilon machine minimization must be non negative integer number." << endl; return(0);
			}
			if (delta_t < 0 || delta_t > 1) {
				cout << "Error: Threshold delta for epsilon machine minimization must be real number in range [0..1]." << endl; return(0);
			}
			if (dist_type != "epsilon" && dist_type != "jaccard") {
				cout << "Error: Unknown distance type." << endl; return(0);
			}
			eps_set.build(cur_input, eps_lib_dir, output_dir, name_of_the_machine_set, L);
			if (!silent) cout << "Built. ";
			if (l > 0) {
				eps_set = eps_set.minimize(l, delta_t, eq_condition, make_dot, make_gap, make_lookup);
				if (!silent) cout << "Minimized. ";
			}
			pairwise_distance(dist_type, eps_set, output_dir, name_of_the_machine_set);
			if (!silent) cout << "Calculated." << endl;
			break;
		case 7: // distanceDiffSets
			if (!silent) cout << "Processing the \"DistanceDiffSets\" command. ";
			check_output_directories(output_dir, eps_lib_dir);
			cmd_file >> sets_num >> diff_sets_name;
			vect_of_sets.clear();
			for (int i = 0; i < sets_num; i++) {
				cmd_file >> cur_dir >> name_of_the_machine_set >> L >> l >> delta_t >> eq_condition;
				cur_input = input_dir;
				cur_input.concat(subdir + cur_dir);
				if (!filesystem::directory_entry(cur_input).exists()) {
					cout << "Error: Input data directory doesn't exist" << endl; return(0);
				}
				if (L <= 0) {
					cout << "Error: History length of epsilon machine must be positive integer number." << endl; return(0);
				}
				if (l < 0) {
					cout << "Error: Length of future for epsilon machine minimization must be non negative integer number." << endl; return(0);
				}
				if (delta_t < 0 || delta_t > 1) {
					cout << "Error: Threshold delta for epsilon machine minimization must be real number in range [0..1]." << endl; return(0);
				}

				eps_set.build(cur_input, eps_lib_dir, output_dir, name_of_the_machine_set, L);
				if (!silent) cout << "Built. ";
				if (l > 0) {
					eps_set = eps_set.minimize(l, delta_t, eq_condition, make_dot, make_gap, make_lookup);
					if (!silent) cout << "Minimized. ";
				}
				vect_of_sets.push_back(eps_set);
			}
			differentL_pairwise_distance(vect_of_sets, output_dir, diff_sets_name);
			if (!silent) cout << "Calculated." << endl;
			break;
		case 8: // likelihood
			if (!silent) cout << "Processing the \"Likelihood\" command. ";
			check_output_directories(output_dir, eps_lib_dir);
			cmd_file >> cur_dir >> name_of_the_machine_set >> seq_dir >> name_of_the_seq_set >> L >> l >> delta_t >> eq_condition >> lk_csv >> lk_json >> lk_seq_json >> lk_rank_penalized >> matching_by;
			cur_input = input_dir; sequences_input = input_dir;
			cur_input.concat(subdir + cur_dir); sequences_input.concat(subdir + seq_dir);
			if (!filesystem::directory_entry(cur_input).exists() || !filesystem::directory_entry(sequences_input).exists()) {
				cout << "Error: Input data directory doesn't exist" << endl; return(0);
			}
			if (L <= 0) {
				cout << "Error: History length of epsilon machine must be positive integer number." << endl; return(0);
			}
			if (l < 0) {
				cout << "Error: Length of future for epsilon machine minimization must be non negative integer number." << endl; return(0);
			}
			if (delta_t < 0 || delta_t>1) {
				cout << "Error: Threshold delta for epsilon machine minimization must be real number in range [0..1]." << endl; return(0);
			}
			eps_set.build(cur_input, eps_lib_dir, output_dir, name_of_the_machine_set, L);
			if (!silent) cout << "Built. ";
			if (l > 0) {
				eps_set = eps_set.minimize(l, delta_t, eq_condition, make_dot, make_gap, make_lookup);
				if (!silent) cout << "Minimized. ";
			}
			likelihood(eps_set, sequences_input, output_dir, name_of_the_machine_set, name_of_the_seq_set, lk_csv, lk_json, lk_seq_json, lk_rank_penalized, matching_by);
			if (!silent) cout << "Calculated." << endl;
			break;
		case 9: // microstates
			if (!silent) cout << "Processing the \"Microstates\" command. ";
			check_output_directories(output_dir, eps_lib_dir);
			cmd_file >> cur_dir >> name_of_the_machine_set >> observation_interval;
			cur_input = input_dir;
			cur_input.concat(subdir + cur_dir);
			if (!filesystem::directory_entry(cur_input).exists()) {
				cout << "Error: Input data directory doesn't exist." << endl; return(0);
			}
			microstate_characteristic(cur_input, output_dir, observation_interval, name_of_the_machine_set);
			if (!silent) cout << "Calculated." << endl;
			break;
		case 10: //message
			if (!silent) cout << "Processing the \"Message\" command. ";
			cmd_file >> message_mode;
			if (message_mode == "silent") {
				if (!silent) cout << "Start silent." << endl;
				silent = true;
			}
			else if (message_mode == "verbose") {
				cout << "Start verbose." << endl;
				silent = false;
			}
			else cout << "Error: unknown message mode." << endl;
			break;
		case 11: // dendrogram
			//(eps_machine eps, deque<double> deltas, filesystem::path output_path, string eps_filename)
			if (!silent) cout << "Processing the \"Dendrogram\" command. ";
			check_output_directories(output_dir, eps_lib_dir);
			cmd_file >> cur_dir >> name_of_the_machine_set >> L >> l >> eq_condition >> num_of_deltas;
			deltas.clear();
			for (int i = 0; i < num_of_deltas; i++) {
				double xxx; 
				cmd_file >> xxx; deltas.push_back(xxx);
			}
			cmd_file >> format;
			cur_input = input_dir;
			cur_input.concat(subdir + cur_dir);
			if (!filesystem::directory_entry(cur_input).exists()) {
				cout << "Error: Input data directory doesn't exist" << endl; return(0);
			}
			if (L <= 0) {
				cout << "Error: History length of epsilon machine must be positive integer number." << endl; return(0);
			}
			/*if (l < 0) {
				cout << "Error: Length of future for epsilon machine minimization must be non negative integer number." << endl; return(0);
			}
			if (delta_t < 0 || delta_t > 1) {
				cout << "Error: Threshold delta for epsilon machine minimization must be real number in range [0..1]." << endl; return(0);
			}*/
			
			eps_set.build(cur_input, eps_lib_dir, output_dir, name_of_the_machine_set, L);
			if (!silent) cout << "Built. ";
			/*if (l > 0) {
				eps_set = eps_set.minimize(l, delta_t, eq_condition, make_dot, make_gap, make_lookup);
				if (!silent) cout << "Minimized. ";
			}*/
			minimization_states_dendrogram(eps_set, name_of_the_machine_set, deltas, output_dir, format);
			if (!silent) cout << "Calculated." << endl;
			break;
		case 12: // comment in cmd_file, identifier '#'
			getline(cmd_file, command);
			break;
		default:
			cout << "Error: Unknown command." << endl;
			getline(cmd_file, command);
			break;
		}
	}
	if ((string)(argv[1]) == "testall") {
		filesystem::path del_path = filesystem::current_path().parent_path(); del_path.concat(subdir + "test" + subdir + "test_output");
		filesystem::remove_all(del_path);
		cout << "Testing completed successfully." << endl;
	}
	else if (!silent) cout << "Completed successfully!" << endl;

}
