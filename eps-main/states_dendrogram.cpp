#include "std_lib.hpp"
#include "directory_path.hpp"
#include "set_of_eps_machines.hpp"
#include "epsilon_machine.hpp"

string get_color_intensity(set<string> united_words) {
	// \"A\":\"red\", \"B\":\"blue\",\"C\":\"green\",\"D\":\"orange\", \"E\":\"pink\"
	double colr[5] = { 0 };
	int sz = united_words.size();
	int k = 1, w_len = (*united_words.begin()).size(), s = 0;
	for (int i = 0; i < w_len; i++) {
		s += k;
		for (auto m : united_words) {
			colr[m[i] - 'A'] += k;
		}
		k *= 2;
	}
	string ans = "";
	for (int i = 0; i < 5; i++) {
		colr[i] *= 255.0 / s / sz;
		ans += to_string(colr[i]) + (i + 1 < 5 ? "," : "");
	}
	return ans;
};

void minimization_states_dendrogram(set_of_machines eps_set, string set_name, deque<double> deltas, filesystem::path output_path, string format = "svg") {
	
	string output = output_path.string() + subdir + "Dendrogram" + subdir + set_name;
	int L = eps_set.get_history_length();
	auto machines = eps_set.get_eps();

	filesystem::create_directories(filesystem::path(output));

	//if (deltas.empty() || deltas[0] > 1e-9) deltas.push_front(0);
		//if (abs(deltas[deltas.size() - 1] - 1) > 1e-9) deltas.push_back(1);

	sort(deltas.begin(), deltas.end());

	deltas.push_front(0); deltas.push_back(1); // zero is for pre eps case

	for (auto eps : machines) {
		reverse(deltas.begin(), deltas.end());
		vector<int> num_of_states;
		string filename = eps.get_name() + "_states_dendrogram";

		// test; test.open(output_path.string() + subdir + "Dendrogram" + subdir + filename + ".py");
		if (filesystem::exists(output + subdir + filename + "." + format)) {
			int ind_ = 1;

			while (true) {
				bool exs = filesystem::exists(output + subdir + filename + "_" + to_string(ind_) + "." + format);
				if (!exs) break;
				else ind_++;
			}
			filename = filename + "_" + to_string(ind_);
		}


		ofstream fout; fout.open(output + subdir + filename + ".py");


		fout << "import numpy as np" << endl;
		fout << "import matplotlib.patches as patches" << endl;
		fout << "import matplotlib.pyplot as plt" << endl;

		fout << "def unite(ycoords, x1, x2):" << endl;
		fout << "\tfor y in ycoords:" << endl;
		fout << "\t\tplt.plot([x1, x2], [y, y], color = \"green\", zorder=1);" << endl;
		fout << "\tplt.plot([x2, x2],[ycoords[0], ycoords[-1]], color = \"green\", zorder=1);" << endl;

		fout << "def label_dots(y, word, wd):" << endl;
		fout << "\tcolors = {\"A\":\"red\", \"B\":\"blue\",\"C\":\"green\",\"D\":\"orange\", \"E\":\"pink\"};" << endl;
		fout << "\tx = -wd;  word = word[::-1];" << endl;
		fout << "\tfor w in word:" << endl;
		fout << "\t\trect = patches.Rectangle((x, y-0.4), wd, 0.8, facecolor=colors[w]); x = x - wd;  ax.add_patch(rect);" << endl;


		fout << "def get_rgb_color(red, blue, green, orange, pink):" << endl;
		fout << "\ttotal_intensity = red + blue + green + orange + pink;" << endl;
		fout << "\tred_ratio = red / total_intensity;" << endl;
		fout << "\tblue_ratio = blue / total_intensity;" << endl;
		fout << "\tgreen_ratio = green / total_intensity;" << endl;

		fout << "\tred_ratio += orange / total_intensity;" << endl;
		fout << "\tgreen_ratio += orange / total_intensity;" << endl;

		fout << "\tred_ratio += pink / total_intensity;" << endl;
		fout << "\tblue_ratio += pink / total_intensity;" << endl;

		fout << "\treturn[red_ratio, green_ratio, blue_ratio]" << endl;

		vector<int> figheight = { 2,5,10,40,140,25,30 };
		int figwidth = 10;
		if (deltas.size() < 7) figwidth = 5;
		else if (deltas.size() > 22) figwidth = 15;

		fout << "fig, ax = plt.subplots(figsize=(" << figwidth <<"," << figheight[L - 1] <<"))" << endl;


		vector<int>labels(2);

		vector<map<int, int>> num_of_state_of_word(deltas.size());

		vector<set<pair<int, int>>> class_mask(2);
		for (int i = 0; i < binpow(eps.get_alphabet_size(), eps.get_history_length()); i++) {
			if (eps.get_number_of_state(i) == -1) continue;
			class_mask[0].insert({ 1,i });
			num_of_state_of_word[deltas.size() - 1][i] = 1;
		}
		int k = 1;
		int delt_cnt = deltas.size() - 2;
		bool error_in_tree_structure = false;
		num_of_states.push_back(eps.get_number_of_states());
		for (int zz = 1; zz < deltas.size(); zz++) {
			double d = deltas[zz];
			int state_num = 0, min_class_number_with_same_parent = 0, cur_parent = 0;
			auto min_eps = eps; min_eps.minimize(L, d);
			num_of_states.push_back(min_eps.get_number_of_states());
			/*cout << "delta = " << d << " states = " << min_eps.get_number_of_states() << endl;
			for (int i = 0; i < binpow(eps.get_alphabet_size(), eps.get_history_length()); i++) {
				cout << min_eps.get_word(i) << " - " << min_eps.get_number_of_state(i) << endl;
			}*/

			vector<int> relabeling(min_eps.get_number_of_states(), 0);
			for (auto cur : class_mask[(k + 1) % 2]) {

				int new_state = min_eps.get_number_of_state(cur.second);

				if (cur_parent != cur.first && relabeling[new_state] != 0) {
					error_in_tree_structure = true;
				}

				if (relabeling[new_state] == 0) {
					state_num++;  relabeling[new_state] = state_num;
				}

				if (cur_parent != cur.first) {
					cur_parent = cur.first;
					min_class_number_with_same_parent = relabeling[new_state];
				}

				if (relabeling[new_state] < min_class_number_with_same_parent) {
					error_in_tree_structure = true;
				}

				class_mask[k].insert({ relabeling[new_state] , cur.second });
			}
			if (error_in_tree_structure) break;
			for (auto x : class_mask[k]) {
				num_of_state_of_word[delt_cnt][x.second] = x.first;
			}
			delt_cnt--;
			k = (k + 1) % 2;
			class_mask[k].clear();
		}
		if (error_in_tree_structure) {
			cout << filename << " - Error in tree structure!" << endl;
			fout.close();
			filesystem::remove(output + subdir + filename + ".py");
			continue;
		}
		vector<int> ordered_words;
		for (auto it = class_mask[(k + 1) % 2].begin(); it != class_mask[(k + 1) % 2].end(); ++it) {
			ordered_words.push_back(it->second);
		}

		fout << "state_ycoords = [";
		for (int i = 1; i <= ordered_words.size(); i++) {
			fout << (i == 1 ? "" : ",") << i;
		}
		fout << "];" << endl;

		fout << "state_words = [";
		for (int i = 0; i < ordered_words.size(); i++) {
			fout << "\"" << eps.get_word(ordered_words[i]) << "\"" << (i + 1 == ordered_words.size() ? "" : ",");
		}
		fout << "];" << endl;

		vector<map<int, double>> union_y_coords(deltas.size());
		vector<double> delta_x_coords(deltas.size(), 0);

		reverse(deltas.begin(), deltas.end());
		reverse(num_of_states.begin(), num_of_states.end());

		fout << "deltas = [\"pre " << "(#" << num_of_states[0]-2 << ")\"";
		for (int i = 1; i < deltas.size() - 1; i++) {
			fout << ",\"" << deltas[i] << " (#" << num_of_states[i]-2 << ")" << "\"";
		}
		fout << "];" << endl;
		fout << "delt_positions  = [0";
		for (int i = 1; i < deltas.size() - 1; i++) {
			delta_x_coords[i] = 1.0 * ordered_words.size() * deltas[i] / deltas[deltas.size() - 2] + 0.07 * ordered_words.size();
			fout << "," << delta_x_coords[i];
		}
		fout << "];" << endl;

		//deltas.push_front(-1); // for pre eps case

		for (int j = 1; j <= ordered_words.size(); j++) {
			union_y_coords[0][j] = j;
		}

		/*cout << "ordering - union" << endl;
		for (int dlt = 0; dlt < deltas.size(); dlt++) {
			cout << "delta = " << deltas[dlt] << endl;
			for (int j = 0; j < ordered_words.size(); j++) {
				cout << num_of_state_of_word[dlt][ordered_words[j]] << " ";
			}
			cout << endl;
		}*/

		//draw colors for pre

		{
			set<string> united_words;
			int rect_y1 = 1e9, rect_y2 = -1;
			for (int j = 0; j < ordered_words.size(); j++) {
				united_words.insert(eps.get_word(ordered_words[j]));
				rect_y1 = j + 1; rect_y2 = j + 1;
				string color = get_color_intensity(united_words);

				fout << "rect = patches.Rectangle((" << delta_x_coords[0] << "," << rect_y1 - 0.5 << "), " << delta_x_coords[1] - delta_x_coords[0] << ",";
				fout << rect_y2 - rect_y1 + 1 << ", facecolor = get_rgb_color(" << color << "), alpha = 0.5); ax.add_patch(rect);" << endl;

				united_words.clear();
			}
		}

		///
		for (int i = 1; i < deltas.size() - 1; i++) {
			//what is united with ith delta
			set<int> unite; int cur_class = 1; set<string> united_words;
			int rect_y1 = 1e9, rect_y2 = -1;
			for (int j = 0; j <= ordered_words.size(); j++) {
				if (j == ordered_words.size() || num_of_state_of_word[i][ordered_words[j]] != cur_class) {//output

					double min_coord = 1e9, max_coord = -1;
					fout << "unite([";
					for (auto it = unite.begin(); it != unite.end(); it++) {
						fout << union_y_coords[i - 1][*it] << (next(it) == unite.end() ? "" : ",");
						min_coord = min(min_coord, union_y_coords[i - 1][*it]);
						max_coord = max(max_coord, union_y_coords[i - 1][*it]);
					}
					fout << "]," << delta_x_coords[i - 1] << "," << delta_x_coords[i] << ");" << endl;
					string color = get_color_intensity(united_words);
					if (i + 1 < deltas.size() - 1) {
						fout << "rect = patches.Rectangle((" << delta_x_coords[i] << "," << rect_y1 - 0.5 << "), " << delta_x_coords[i + 1] - delta_x_coords[i] << ",";
						fout << rect_y2 - rect_y1 + 1 << ", facecolor = get_rgb_color(" << color << "), alpha = 0.5); ax.add_patch(rect);" << endl;
					}

					union_y_coords[i][cur_class] = (min_coord + max_coord) / 2.0;
					if (j < ordered_words.size()) cur_class = num_of_state_of_word[i][ordered_words[j]];
					unite.clear(); united_words.clear(); rect_y1 = 1e9; rect_y2 = -1;
				}
				if (j < ordered_words.size()) {
					unite.insert(num_of_state_of_word[i - 1][ordered_words[j]]);
					rect_y1 = min(rect_y1, j + 1), rect_y2 = max(rect_y2, j + 1);
					united_words.insert(eps.get_word(ordered_words[j]));
				}
			}
		}

		fout << "plt.yticks(state_ycoords, state_words);" << endl;

		fout << "plt.xticks(delt_positions, deltas);" << endl;
		fout << "plt.xlabel(\"delta\", labelpad=8);" << endl;
		fout << "plt.xticks(rotation = 45);" << endl;


		fout << "word_len = len(state_words[0]);" << endl;
		fout << "point_width = " << 1.0*figheight[L-1]/figwidth << "*delt_positions[-1] / state_ycoords[-1]; " << endl;
		fout << "for x in state_ycoords :" << endl;
		fout << "\tlabel_dots(x, state_words[x - 1], point_width);" << endl;
		fout << "ax.set_ylim(0, state_ycoords[-1] + 1);" << endl;
		fout << "ax.set_xlim(-1.1*word_len * point_width, delt_positions[-1])" << endl;

		fout << "plt.tight_layout();" << endl;
		fout << "plt.savefig(\"" << output << subdir << filename << "." << format << "\", format=\"" << format << "\");" << endl;
		fout << "#plt.show();" << endl;
		fout.close();

		/// run python code
		system((output + subdir + filename + ".py").c_str());
		///

		//filesystem::remove(output + subdir + filename + ".py");
	}
}

