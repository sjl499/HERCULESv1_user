//SJL: 11/15
/*
IO functions for the HERCULES code
*/

#ifndef HERCULES_IO_H
#define HERCULES_IO_H

void read_input(planet& p, parameters& param, int flag_version_read=0, std::string input_file="HERCULES_input.txt");
void write_binary_structure(planet& p, parameters& params, std::string fileID );
void read_binary_structure(planet& p, parameters& params, std::string file_name );


#endif
