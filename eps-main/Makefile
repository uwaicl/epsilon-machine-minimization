CC = g++
CFLAGS=-std=c++17

objects = main.o likelihood.o distance.o microstates.o merge_data.o eps_building.o eps_minimization.o eps_output.o eps_state_distance.o eps_to_json.o set_of_eps_machines_impl.o

epsilon_machine: $(objects)
	@echo "Compiling epsilon machine..."
	$(CC) $(CFLAGS) $(objects) -o epsilon_machine


main.o : std_lib.hpp epsilon_machine.hpp set_of_eps_machines.hpp eps_analysis.hpp
	$(CC) $(CFLAGS) -c -o main.o main.cpp
likelihood.o : std_lib.hpp epsilon_machine.hpp set_of_eps_machines.hpp directory_path.hpp
	$(CC) $(CFLAGS) -c -o likelihood.o likelihood.cpp
distance.o : std_lib.hpp epsilon_machine.hpp set_of_eps_machines.hpp directory_path.hpp
	$(CC) $(CFLAGS) -c -o distance.o distance.cpp
microstates.o : std_lib.hpp epsilon_machine.hpp set_of_eps_machines.hpp directory_path.hpp
	$(CC) $(CFLAGS) -c -o microstates.o microstates.cpp
merge_data.o : std_lib.hpp
	$(CC) $(CFLAGS) -c -o merge_data.o merge_data.cpp
eps_building.o : std_lib.hpp epsilon_machine.hpp
	$(CC) $(CFLAGS) -c -o eps_building.o eps_building.cpp
eps_minimization.o : std_lib.hpp epsilon_machine.hpp disjoint_set_union.hpp
	$(CC) $(CFLAGS) -c -o eps_minimization.o eps_minimization.cpp
eps_output.o : std_lib.hpp epsilon_machine.hpp
	$(CC) $(CFLAGS) -c -o eps_output.o eps_output.cpp
eps_state_distance.o : std_lib.hpp epsilon_machine.hpp
	$(CC) $(CFLAGS) -c -o eps_state_distance.o eps_state_distance.cpp
eps_to_json.o : std_lib.hpp epsilon_machine.hpp
	$(CC) $(CFLAGS) -c -o eps_to_json.o eps_to_json.cpp
set_of_eps_machines_impl.o : std_lib.hpp epsilon_machine.hpp set_of_eps_machines.hpp directory_path.hpp
	$(CC) $(CFLAGS) -c -o set_of_eps_machines_impl.o set_of_eps_machines_impl.cpp

clean :
	-rm $(objects) epsilon_machine
cleanWin :
	del $(objects) epsilon_machine.exe