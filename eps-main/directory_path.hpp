#ifndef _DIRECTORY_PATH_H_

#define _DIRECTORY_PATH_H_

#include "std_lib.hpp"

class my_path {
	vector<string> directories;
	string path;
public:
	my_path() {	}
	my_path(string initial_path) {
		filesystem::create_directories(initial_path);
		path = initial_path + "\\";
	}
	string get() { return path; }
	void set(string new_path) {
		filesystem::create_directories(new_path);
		path = new_path + "\\";
	}
	void add(string new_dir) {
		directories.push_back(new_dir);
		filesystem::create_directories(path + new_dir);
		path += new_dir + "\\";
	}
	void pop() {
		if (directories.empty()) return;
		path = path.substr(0, path.size() - directories.back().size() - 1);
		directories.pop_back();
	}
};


#endif // !_DIRECTORY_PATH_H_


  