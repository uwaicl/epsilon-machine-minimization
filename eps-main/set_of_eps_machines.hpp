#ifndef _SET_OF_EPS_MACHINES_H_
#define _SET_OF_EPS_MACHINES_H_


#include "std_lib.hpp"
#include "directory_path.hpp"
#include "epsilon_machine.hpp"

class set_of_machines {
	string input_dir_name, output_dir, name, short_name, detailed_info;
	int history_length = 0, length_of_future = 0;
	double delta_t = 0;
	string equivalence_condition, short_eq_condition;
	bool minimized = false;
	filesystem::path eps_lib_path;
	vector<pair<eps_machine, string>> eps_and_path;
	bool find_built_machine(filesystem::path search_path, string filename, eps_machine& eps);
	void building_error(filesystem::path file_path);
	void minimization_error(filesystem::path file_path);
	void clear();
public:
	string get_name() { return name; };
	string get_short_name() { return short_name; };
	string get_detail_info() { return detailed_info; };
	string get_input_dir_name() { return input_dir_name; };
	string get_short_eq_condition() { return short_eq_condition; };

	int get_history_length() { return history_length; };
	int get_length_of_future() { return length_of_future; };
	double get_delta() { return delta_t; };
	bool is_minimized() { return minimized; };
	vector<eps_machine> get_eps();
	friend vector<eps_machine> get_eps(vector< set_of_machines> set_of_sets);

	void build(filesystem::path input_dir_path, filesystem::path output_lib_path, filesystem::path output_path, string set_name, int L, bool make_dot = 0, bool make_gap = 0, bool make_lookup = 0);
	friend pair<eps_machine, string> build_one_file(set_of_machines eps, filesystem::path input_file_path, filesystem::path output_lib_path, filesystem::path output_path, string set_name, int L, bool make_dot, bool make_gap, bool make_lookup);
	set_of_machines minimize(int l, double d, bool checking_transition_probabilities = true, bool strict_comparison_condition = true, bool check_only_for_maximum_length = true, bool make_dot = 0, bool make_gap = 0, bool make_lookup = 0);
	set_of_machines minimize(int l, double d, string eq_condition, bool make_dot = 0, bool make_gap = 0, bool make_lookup = 0);

};

#endif // !_SET_OF_EPS_MACHINES_H_