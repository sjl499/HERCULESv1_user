//SJL 18/9/22
//The header for parser functions to accept input variable in a more general format 
/*This file is only slightly adapted from a similar set of functions in SWIFT.
 * Copyright (c) 2016 James Willis (james.s.willis@durham.ac.uk)
 *               2017 Peter W. Draper (p.w.draper@durham.ac.uk)
 *
 * Redistribute it and/or modification of this is 
 * under the terms of the GNU Lesser General Public License as published
 * by the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 */

#ifndef INPUT_PARSER_H
#define INPUT_PARSER_H


/* Main header. */
//#include <header.h>

/* Standard headers */
#include <stdio.h>
#include <iostream>
#include <fstream>

/* Some constants. */
/** Maximum length for one parser line or stored string value. */
#define PARSER_MAX_LINE_SIZE 256
/** Maximum number of parameters stored from one input file. */
#define PARSER_MAX_NO_OF_PARAMS 600
/** Maximum number of sections stored from one input file. */
#define PARSER_MAX_NO_OF_SECTIONS 64

/** \brief A parameter entry read from the input file. */
struct parameter {
  /** Full parameter name, including any section prefix. */
  char name[PARSER_MAX_LINE_SIZE];
  /** Parameter value as read from the file. */
  char value[PARSER_MAX_LINE_SIZE];
  /** Flag set when the parameter has been retrieved by the parser API. */
  int used;
  /** Flag set when the value was generated from an optional default. */
  int is_default;
};

/** \brief A section heading read from the input file. */
struct section {
  /** Section name. */
  char name[PARSER_MAX_LINE_SIZE];
};

/** \brief Full parser state for one input file. */
struct input_params {
  /** Sections found in the input file. */
  struct section section[PARSER_MAX_NO_OF_SECTIONS];
  /** Parameters found in the input file. */
  struct parameter data[PARSER_MAX_NO_OF_PARAMS];
  /** Number of stored sections. */
  int sectionCount;
  /** Number of stored parameters. */
  int paramCount;
  /** Name of the file being parsed. */
  char fileName[PARSER_MAX_LINE_SIZE];
};

//Taking from elsewhere in SWIFT as needed for some functions in this parser
char *trim_leading(char *s);
char *trim_trailing(char *s);
char *trim_both(char *s);


/* Public API. */
void parser_init(const char *file_name, struct input_params *params);
void parser_read_file(const char *file_name, struct input_params *params);
void parser_print_params(const struct input_params *params);

int parser_does_param_exist(struct input_params *params, const char *name);

int parser_get_param_int(struct input_params *params, const char *name);


char parser_get_param_char(struct input_params *params, const char *name);
int parser_get_param_int(struct input_params *params, const char *name);
float parser_get_param_float(struct input_params *params, const char *name);
double parser_get_param_double(struct input_params *params, const char *name);
long long parser_get_param_longlong(struct input_params *params,
                                    const char *name);
void parser_get_param_string(struct input_params *params, const char *name,
                             char *retParam);

int parser_does_param_exist(struct input_params *params, const char *name);

char parser_get_opt_param_char(struct input_params *params, const char *name,
                               char def);
int parser_get_opt_param_int(struct input_params *params, const char *name,
                             int def);
float parser_get_opt_param_float(struct input_params *params, const char *name,
                                 float def);
double parser_get_opt_param_double(struct input_params *params,
                                   const char *name, double def);

long long parser_get_opt_param_longlong(struct input_params *params,
                                        const char *name, long long def);
void parser_get_opt_param_string(struct input_params *params, const char *name,
                                 char *retParam, const char *def);
void parser_get_param_char_array(struct input_params *params, const char *name,
                                 int nval, char *values);
void parser_get_param_int_array(struct input_params *params, const char *name,
                                int nval, int *values);
void parser_get_param_float_array(struct input_params *params, const char *name,
                                  int nval, float *values);
void parser_get_param_double_array(struct input_params *params,
                                   const char *name, int nval, double *values);
void parser_get_param_longlong_array(struct input_params *params,
                                     const char *name, int nval,
                                     long long *values);
int parser_get_opt_param_char_array(struct input_params *params,
                                    const char *name, int nval, char *values);
int parser_get_opt_param_int_array(struct input_params *params,
                                   const char *name, int nval, int *values);

int parser_get_opt_param_float_array(struct input_params *params,
                                     const char *name, int nval, float *values);
int parser_get_opt_param_double_array(struct input_params *params,
                                      const char *name, int nval,
                                      double *values);
int parser_get_opt_param_longlong_array(struct input_params *params,
                                        const char *name, int nval,
                                        long long *values);
void parser_get_param_string_array(struct input_params *params,
                                   const char *name, int *nval, char ***values);
int parser_get_opt_param_string_array(struct input_params *params,
                                      const char *name, int *nval,
                                      char ***values, int ndef,
                                      const char *def[]);
void parser_free_param_string_array(int nval, char **values);

//Also definining and error and message statement to avoid having to edit some functions. Modified so as not to need other parameters from rest of swift
/** Print a parser error with file, function, and line information. */
#define error(s, ...)                                                      \
  ({                                                                       \
    fflush(stdout);                                                        \
    fprintf(stderr, "%s %s:%s():%i: " s "\n", "", \
            __FILE__, __FUNCTION__, __LINE__, ##__VA_ARGS__);              \
  })

/** Print a parser status message with function information. */
#define message(s, ...)                                                 \
  ({                                                                    \
    printf("%s %s: " s "\n", "", __FUNCTION__, \
           ##__VA_ARGS__);                                              \
  })

#endif /* INPUT_PARSER_H */
