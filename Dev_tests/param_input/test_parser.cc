//SJL 9/22
//Code to test the parameter in put file modified from SWIFT
//    Copyright (c) 2016 James Willis (james.s.willis@durham.ac.uk)
//    2017-2018 Peter W. Draper (p.w.draper@durham.ac.uk)

#include <iostream>
#include <fstream>
#include <vector>
#include <string>

#include "parser.h"

//helpful for passing char arrays
char** CreateCharMatrix(int ncol, int nrow){
  char**matrix;
  matrix=new char*[ncol];
  for (int i=0;i<ncol;i++){
    matrix[i]=new char[nrow];
  }
  return (matrix);
}


int main(int argc, char *argv[])
{

  std::clock_t start;
  start = std::clock();

  //Select and read in the parameter file
  char *param_filename = NULL;//"test_param_file.yml";
  param_filename = argv[1];
  std::cout <<param_filename << std::endl;

  struct input_params *params =
      (struct input_params *)malloc(sizeof(struct input_params));

  parser_read_file(param_filename, params);

  //Read ints
  int temp;
  temp=parser_get_param_int(params, "test:fish2");
  std::cout << temp << std::endl;
  temp=parser_get_param_int(params, "fish");
  std::cout << temp << std::endl;

  //Read char
  char temp2;
  temp2=parser_get_param_char(params,"Cosmology:tomato");
  std::cout << temp2 << std::endl;

  //Read string in as char
  char temp_str[200] = "";
  parser_get_param_string(params,"Cosmology:tomato", temp_str);
  std::cout << temp_str << std::endl;

  //Read double
  double temp_db;
  temp_db=parser_get_param_double(params,"grape");
  std::cout << temp_db << std::endl;

  //Read in array of strings
  char** matrix;
  matrix=CreateCharMatrix(3,600);
  int Nval=0;
  Nval=parser_get_opt_param_int(params, "fish",0);
  
  parser_get_param_string_array(params,"trend:Big",&Nval,&matrix);

  for (int i=0;i<Nval; i++){
    std::cout << matrix[i] << std::endl;
  }

  //Read in array of doubles
  std::cout << "Double arr" << std::endl;
  double *temp_db_arr;
  Nval=4;
  temp_db_arr=(double *)malloc(Nval * sizeof(double));
  parser_get_opt_param_double_array(params, "trend:Small", Nval,
                                      temp_db_arr);

  for (int i=0;i<Nval; i++){
    std::cout << temp_db_arr[i] << std::endl;
  }
  
  parser_print_params(params);


  
  std::cout << "Hello world" << std::endl;

  std::cout<< "Back to main" << std::endl;

  std::cout << "run time (s) " << (std::clock() - start) / (double)(CLOCKS_PER_SEC)  << std::endl;
  
  return 0;
}
