#include "std_lib.hpp"
#include "directory_path.hpp"
#include "set_of_eps_machines.hpp"
#include "epsilon_machine.hpp"

bool set_of_machines::find_built_machine(filesystem::path search_path, string filename, eps_machine& eps) {
	auto rec_dir_it = filesystem::recursive_directory_iterator(search_path);
	for (auto& dirEntry : rec_dir_it)
	{
		if (!dirEntry.is_directory() && dirEntry.path().filename().string() == filename + ".json") {
			ifstream fin; fin.open(dirEntry.path());
			json j; fin >> j;
			bool completed = false;
			j.at("zzz_completed_description_zzz").get_to(completed);
			if (completed) {
				eps = j;
				fin.close();
				return true;
			}
			else return false;
		}
	}
	return false;
}
void set_of_machines::building_error(filesystem::path file_path) {
	cout << "Build error: The file cannot be opened, or the file contains the wrong data format. From file: " << endl;
	cout << file_path << endl;
	cout << "The input file must contain only uppercase letters of the Latin alphabet" << endl;
	exit(0);
}
void set_of_machines::minimization_error(filesystem::path file_path) {
	cout << "Error: non deterministic minimization. From file:" << endl;
	cout << file_path << endl;
	cout << "Fatal error! Contact the creator!" << endl;
	exit(0);
}
vector<eps_machine> set_of_machines::get_eps() {
	vector<eps_machine> eps_set;
	for (int i = 0; i < eps_and_path.size(); i++) eps_set.push_back(eps_and_path[i].first);
	return eps_set;
}
vector<eps_machine> get_eps(vector< set_of_machines> set_of_sets) {
	vector<eps_machine> eps_set;
	for (int i = 0; i < set_of_sets.size(); i++) {
		for (int j = 0; j < set_of_sets[i].eps_and_path.size(); j++) eps_set.push_back(set_of_sets[i].eps_and_path[j].first);
	}
	return eps_set;
};

void set_of_machines::clear() {
	input_dir_name.clear();
	output_dir.clear(); name.clear(); short_name.clear(); detailed_info;
	history_length = length_of_future = delta_t = 0;
	equivalence_condition.clear(); short_eq_condition.clear();
	minimized = false;
	eps_lib_path.clear();
	eps_and_path.clear();
}

pair<eps_machine, string> build_one_file(set_of_machines eps, filesystem::path input_file_path, filesystem::path output_lib_path, filesystem::path output_path, string set_name, int L, bool make_dot, bool make_gap, bool make_lookup)
{
	bool warn = !silent;
	//cout << dirEntry.path().string() << endl;
	string cur_filename = input_file_path.stem().string();
	string cur_mode;
	for (int i = cur_filename.length() - 1; i >= 0; i--) {
		if (cur_filename[i] == '_') break;
		cur_mode += cur_filename[i];
	}
	reverse(cur_mode.begin(), cur_mode.end());

	string eps_name = input_file_path.stem().string() + "_L" + to_string(L);
	eps_machine EM;
	bool found = eps.find_built_machine(eps.eps_lib_path, eps_name, EM);
	if (!found) {
		if (warn) {
			cout << endl << "Attention! Not all machines are found in the library, it will take time to build them. " << endl;
			warn = false;
		}
		//cout << dirEntry.path().stem().string() << " not found" << endl;
		bool successful_build = EM.build(eps_name, input_file_path, L, cur_mode);
		if (!successful_build) eps.building_error(input_file_path);
		EM.make_JSON(output_lib_path.string());
	}
	//eps.eps_and_path.push_back({ EM, output_lib_path.string() });
	if (make_dot) {
		EM.make_DOT(output_path.string() + subdir + "DOT_files" + subdir + set_name + subdir, 1, 1);
	}
	if (make_gap) {
		EM.make_GAP(output_path.string() + subdir + "G_files" + subdir + set_name + subdir);
	}
	if (make_lookup) {
		EM.make_LOOKUP(output_path.string() + subdir + "LOOKUP_CSV_files" + subdir + set_name + subdir);
	}
	//cout << dirEntry.path().stem().string() << " building finished" << endl;
	return make_pair(EM, output_lib_path.string());
};


void set_of_machines::build(filesystem::path input_dir_path, filesystem::path output_lib_path, filesystem::path output_path, string set_name, int L, bool make_dot, bool make_gap, bool make_lookup){
	clear();
	input_dir_name = input_dir_path.string();
	output_dir = output_path.string();
	name = set_name;
	short_name = "PRE_" + name + "_L" + to_string(L);
	detailed_info = "epsilon machines built according to the data of the \"" + input_dir_name + "\" directory with a history length equal to L = " + to_string(L);
	history_length = L;
	eps_lib_path = output_lib_path;
	if (make_dot) {
		filesystem::create_directories(output_path.string() + subdir + "DOT_files" + subdir + set_name);
	}
	if (make_gap) {
		filesystem::create_directories(output_path.string() + subdir + "G_files" + subdir + set_name);
	}
	if (make_lookup) {
		filesystem::create_directories(output_path.string() + subdir + "LOOKUP_CSV_files" + subdir + set_name);
	}
	my_path cur_output_dir(output_lib_path.string() + subdir + name);
	
	if (!(filesystem::is_directory(input_dir_path))) {
		eps_and_path.push_back(build_one_file(*this, input_dir_path, output_lib_path.string() + subdir + name + subdir, output_path, set_name, L, make_dot, make_gap, make_lookup));
		return;
	}

	auto rec_dir_it = filesystem::recursive_directory_iterator(input_dir_path); //before this step must check for the case of a single file
	int cur_depth = 0;
	
	for (auto& dirEntry : rec_dir_it)
	{
		while (rec_dir_it.depth() < cur_depth) {
			cur_output_dir.pop();
			cur_depth--;
		}
		if (dirEntry.is_directory()) {
			cur_output_dir.add(dirEntry.path().filename().string());
			cur_depth++;
		}
		else {
			eps_and_path.push_back(build_one_file(*this, dirEntry.path(), cur_output_dir.get(), output_path, set_name, L, make_dot, make_gap, make_lookup));
		}
	}
};

set_of_machines set_of_machines::minimize(int l, double d, string eq_condition, bool make_dot, bool make_gap, bool make_lookup) {
	bool ptp = 0, strict = 0, maxonly = 0;
	if (eq_condition == "comp_pairwise_prob"){
		ptp = 1; strict = 0; maxonly = 0;
	}
	else if (eq_condition == "calc_strict_maxonly") {
		ptp = 0; strict = 1; maxonly = 1;
	}
	else if (eq_condition == "calc_strict_uptomax") {
		ptp = 0; strict = 1; maxonly = 0;
	}
	else if (eq_condition == "calc_nonstrict_maxonly") {
		ptp = 0; strict = 0; maxonly = 1;
	}
	else if (eq_condition == "calc_nonstrict_uptomax") {
		ptp = 0; strict = 0; maxonly = 0;
	}
	else {
		cout << "Error: Unknown condition of comparing states for equivalence" << endl;
		exit(0);
	}
	return minimize(l, d, ptp, strict, maxonly, make_dot, make_gap, make_lookup);
};

set_of_machines set_of_machines::minimize(int l, double d, bool checking_transition_probabilities, bool strict_comparison_condition, bool check_only_for_maximum_length, bool make_dot, bool make_gap, bool make_lookup) {
	set_of_machines eps_min;
	eps_min.input_dir_name = input_dir_name;
	eps_min.output_dir = output_dir;
	eps_min.name = name;
	string d_short = (abs(d - 1) > 0.0001 ? to_string(d).substr(2, 3) : "1e0");

	eps_min.short_name = "MIN_" + name + "_L" + to_string(history_length) + "_l" + to_string(l) + "_d" + d_short;
	eps_min.detailed_info = detailed_info + " and minimized with parameters: length of the future l = " + to_string(l) + " threshold delta for state comparison d = " + to_string(d);

	eps_min.history_length = history_length;
	eps_min.eps_lib_path = eps_lib_path;
	eps_min.length_of_future = l;
	eps_min.delta_t = d;
	eps_min.minimized = true;

	if (make_dot) {
		filesystem::create_directories(output_dir + subdir + "DOT_files" + subdir + name);
	}
	if (make_gap) {
		filesystem::create_directories(output_dir + subdir + "G_files" + subdir + name);
	}
	if (make_lookup) {
		filesystem::create_directories(output_dir + subdir + "LOOKUP_CSV_files" + subdir + name);
	}
	bool warn = !silent;
	for (int i = 0; i < eps_and_path.size(); i++) {
		eps_machine EM;
		string EM_path = eps_and_path[i].second;
		string d_short = (abs(d - 1) > 0.0001 ? to_string(d).substr(2, 3) : "1e0");

		string new_name = eps_and_path[i].first.get_name() + "_l" + to_string(l) + "_d" + d_short + "_" + EM.find_short_eq_condition(checking_transition_probabilities, strict_comparison_condition, check_only_for_maximum_length);
		
		bool found = find_built_machine(eps_lib_path, new_name, EM);
		if (!found) {
			if (warn) {
				cout << endl << "Attention! Not all machines are found in the library, it will take time to build them. " << endl;
				warn = false;
			}
			//cout << eps_and_path[i].second << " d = " << d << " not found" << endl;
			EM = eps_and_path[i].first;
			EM.change_name(new_name);
			bool successful_minimization = EM.minimize(l, d);
			if (!successful_minimization) minimization_error(EM.get_observation_sequence_file());
			EM.make_JSON(EM_path);
		}
		if (make_dot) {
			EM.make_DOT(output_dir + subdir + "DOT_files" + subdir + name + subdir, 1, 1);
		}
		if (make_gap) {
			EM.make_GAP(output_dir + subdir + "G_files" + subdir + name + subdir);
		}
		if (make_lookup) {
			EM.make_LOOKUP(output_dir + subdir + "LOOKUP_CSV_files" + subdir + name + subdir);
		}
		eps_min.equivalence_condition = EM.get_equivalence_condition();
		eps_min.short_eq_condition = EM.get_short_eq_condition();
		eps_min.eps_and_path.push_back({ EM, EM_path });
		//cout << new_name << " minimization finished" << endl;
	}
	eps_min.detailed_info += " and with method of checking equivalence eq_condition = \"" + eps_min.equivalence_condition + "\""; 
	eps_min.short_name += "_" + eps_min.short_eq_condition;
	return eps_min;
};