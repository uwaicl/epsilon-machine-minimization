#ifndef _EPS_ANALYSIS_H_
#define _EPS_ANALYSIS_H_

#include "std_lib.hpp"
#include "set_of_eps_machines.hpp"

void merge_data_into_one_file(filesystem::path input_dir_path, filesystem::path output_dir_path, string pattern, string res_filename, filesystem::path filelist_output_path, set<string> exclude);

void microstate_characteristic(filesystem::path input_path, filesystem::path output_path, double observation_interval, string res_filename);

void likelihood(set_of_machines eps_set, filesystem::path sequences_path, filesystem::path output_path, string eps_set_name, string string_set_name, bool lk_csv, bool lk_json, bool lk_seq_json, bool lk_rank_penalized, string matching_by);

void differentL_pairwise_distance(vector<set_of_machines> &eps_sets, filesystem::path output_path, string set_filename);

void pairwise_distance(string dist_type, set_of_machines eps_set, filesystem::path output_path, string set_filename);

void minimization_states_dendrogram(set_of_machines eps_set, string set_name, deque<double> deltas, filesystem::path output_path, string format = "svg");

#endif // !_EPS_ANALYSIS_H_
