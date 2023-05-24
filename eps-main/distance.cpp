#include "std_lib.hpp"
#include "directory_path.hpp"
#include "set_of_eps_machines.hpp"
#include "epsilon_machine.hpp"

double epsilon_distance(eps_machine EPS1, eps_machine EPS2) {
	if (EPS1.get_alphabet_size() != EPS2.get_alphabet_size() || EPS1.mode != EPS2.mode)
		return -1;
	int L1 = EPS1.get_history_length(), L2 = EPS2.get_history_length(), alph = EPS1.get_alphabet_size();
	double d = 0;
	for (long long mask = 0; mask < binpow(alph, max(L1,L2)); mask++) {
		int n1 = EPS1.get_number_of_state(mask % binpow(alph, L1));
		int n2 = EPS2.get_number_of_state(mask % binpow(alph, L2));
		for (int event = 0; event < alph; event++) {		
			double p1 = (n1 == -1 ? 0 : EPS1.get_probability(n1, event));
			double p2 = (n2 == -1 ? 0 : EPS2.get_probability(n2, event));
			d += abs(p1 - p2);
		}
	}
	auto coef = (EPS1.mode == "event" ? alph * binpow(alph - 1, max(L1, L2) - 1) : binpow(alph, max(L1, L2)));
	d /= coef;
	return d;
};
double jaccard_distance_occurrence(eps_machine EPS1, eps_machine EPS2) {
	if (EPS1.get_alphabet_size() != EPS2.get_alphabet_size() || EPS1.get_history_length() != EPS2.get_history_length())
		return -1;
	double j_d = 0;
	for (long long mask = 0; mask < binpow(EPS1.get_alphabet_size(), EPS1.get_history_length()); mask++) {
		int sum_min = 0, sum_max = 0;
		int n1 = EPS1.get_number_of_state(mask);
		int n2 = EPS2.get_number_of_state(mask);
		for (int event = 0; event < EPS1.get_alphabet_size(); event++) {
			int occ1 = (n1 == -1 ? 0 : EPS1.get_number_of_occurrences_of_event_after_the_state(n1, event));
			int occ2 = (n2 == -1 ? 0 : EPS2.get_number_of_occurrences_of_event_after_the_state(n2, event));
			sum_min += min(occ1, occ2);
			sum_max += max(occ1, occ2);
		}
		
		if (n1 == -1 && n2 == -1) j_d += 0; // nan if both states are absent in the machines
		else if (sum_max == 0) j_d += 0; // at least one state is present and at least one state is dead
		else j_d += 1 - 1.0 * sum_min / sum_max;
	}
	auto coef = (EPS1.mode == "event" ? EPS1.get_alphabet_size() * binpow(EPS1.get_alphabet_size() - 1, EPS1.get_history_length() - 1) : binpow(EPS1.get_alphabet_size(), EPS1.get_history_length()));
	j_d /= coef;
	return j_d;
};

void pairwise_distance(string dist_type, set_of_machines eps_set, filesystem::path output_path, string set_filename) {
	
	my_path output_dir(output_path.string() + subdir + "Distance");
	string filename = set_filename + "_L" + to_string(eps_set.get_history_length()), d_short;
	if (eps_set.is_minimized()) {
		d_short = (abs(eps_set.get_delta() - 1) > 0.0001 ? to_string(eps_set.get_delta()).substr(2, 3) : "1e0");
		filename += "_l" + to_string(eps_set.get_length_of_future()) + "_d" + d_short + "_" + eps_set.get_short_eq_condition();
	}

		auto eps = eps_set.get_eps();

		ofstream fout; fout.open(output_dir.get() + filename + "_" + dist_type + "_distance_matrix.csv");
		fout << "# matrix of " + dist_type + " distances of " << eps_set.get_detail_info() << endl;
		fout << "#% " << eps_set.get_short_name() << endl;
		vector<vector<double>> dist_matrix(eps.size(), vector<double>(eps.size(), 0));

		for (int i = 0; i < eps.size(); i++) {
			for (int j = i + 1; j < eps.size(); j++) {
				dist_matrix[i][j] = (dist_type == "epsilon" ? epsilon_distance(eps[i], eps[j]) : jaccard_distance_occurrence(eps[i], eps[j]));;
				dist_matrix[j][i] = dist_matrix[i][j];
			}
		}

		for (int i = 0; i < eps.size(); i++) {
			fout << "," << eps[i].get_name();
		}
		fout << endl;
		for (int i = 0; i < eps.size(); i++) {
			fout << eps[i].get_name();
			for (int j = 0; j < eps.size(); j++) {
				fout << "," << setprecision(16) << dist_matrix[i][j];
			}
			fout << endl;
		}
		fout.close();
}

void differentL_pairwise_distance(vector<set_of_machines> &eps_sets, filesystem::path output_path, string diffset_filename) {

	my_path output_dir(output_path.string() + subdir + "Distance");
	string filename = diffset_filename;

	auto eps = get_eps(eps_sets);
	//cout << "Create set." << endl;
	ofstream fout; fout.open(output_dir.get() + filename + "_" + "epsilon" + "_distance_matrix.csv");
	fout << "# matrix of " << "epsilon" << " distances of the sets: ";
	for (int i = 0; i < eps_sets.size(); i++) {
		fout << eps_sets[i].get_detail_info() << " ";
	} 
	fout << endl;
	fout << "#% " << diffset_filename << endl;
	vector<vector<double>> dist_matrix(eps.size(), vector<double>(eps.size(), 0));
	//cout << "Start calculate distance matrix." << endl;
	for (int i = 0; i < eps.size(); i++) {
		for (int j = i + 1; j < eps.size(); j++) {
			dist_matrix[i][j] = epsilon_distance(eps[i], eps[j]);
			dist_matrix[j][i] = dist_matrix[i][j];
		}
	}

	for (int i = 0; i < eps.size(); i++) {
		fout << "," << eps[i].get_name();
	}
	fout << endl;
	for (int i = 0; i < eps.size(); i++) {
		fout << eps[i].get_name();
		for (int j = 0; j < eps.size(); j++) {
			fout << "," << setprecision(16) << dist_matrix[i][j];
		}
		fout << endl;
	}
	fout.close();
	//cout << "Finish." << endl;
}