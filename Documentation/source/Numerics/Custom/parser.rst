.. Documentation for the HERCULES input parser routines

Input parser routines
=========================================================================================================

The HERCULES parameter file is read through a small parser layer defined in
``parser.h`` and ``parser.cc``. These routines store the input file in an
``input_params`` structure and provide typed accessors for required and optional
parameters.

.. important::

   The parser files are only slightly adapted from a similar set of functions
   in SWIFT. The source comments credit James Willis, 2016, and Peter W.
   Draper, 2017. Redistribution and modification are under the terms of the GNU
   Lesser General Public License, either version 3 of the License, or any later
   version.

Public parser API
---------------------------------------------------------------------------------------------------------

These functions are declared in ``parser.h`` and are used by ``read_input`` in
``io_routines.cc`` to read the modified YAML HERCULES parameter file.

.. doxygenstruct:: input_params
   :project: hercules

.. doxygenfunction:: parser_init(const char *file_name, struct input_params *params)
   :project: hercules

.. doxygenfunction:: parser_read_file(const char *file_name, struct input_params *params)
   :project: hercules

.. doxygenfunction:: parser_print_params(const struct input_params *params)
   :project: hercules

.. doxygenfunction:: parser_does_param_exist(struct input_params *params, const char *name)
   :project: hercules

Required single-value accessors
---------------------------------------------------------------------------------------------------------

.. doxygenfunction:: parser_get_param_char(struct input_params *params, const char *name)
   :project: hercules

.. doxygenfunction:: parser_get_param_int(struct input_params *params, const char *name)
   :project: hercules

.. doxygenfunction:: parser_get_param_float(struct input_params *params, const char *name)
   :project: hercules

.. doxygenfunction:: parser_get_param_double(struct input_params *params, const char *name)
   :project: hercules

.. doxygenfunction:: parser_get_param_longlong(struct input_params *params, const char *name)
   :project: hercules

.. doxygenfunction:: parser_get_param_string(struct input_params *params, const char *name, char *retParam)
   :project: hercules

Optional single-value accessors
---------------------------------------------------------------------------------------------------------

.. doxygenfunction:: parser_get_opt_param_char(struct input_params *params, const char *name, char def)
   :project: hercules

.. doxygenfunction:: parser_get_opt_param_int(struct input_params *params, const char *name, int def)
   :project: hercules

.. doxygenfunction:: parser_get_opt_param_float(struct input_params *params, const char *name, float def)
   :project: hercules

.. doxygenfunction:: parser_get_opt_param_double(struct input_params *params, const char *name, double def)
   :project: hercules

.. doxygenfunction:: parser_get_opt_param_longlong(struct input_params *params, const char *name, long long def)
   :project: hercules

.. doxygenfunction:: parser_get_opt_param_string(struct input_params *params, const char *name, char *retParam, const char *def)
   :project: hercules

Array accessors
---------------------------------------------------------------------------------------------------------

.. doxygenfunction:: parser_get_param_char_array(struct input_params *params, const char *name, int nval, char *values)
   :project: hercules

.. doxygenfunction:: parser_get_param_int_array(struct input_params *params, const char *name, int nval, int *values)
   :project: hercules

.. doxygenfunction:: parser_get_param_float_array(struct input_params *params, const char *name, int nval, float *values)
   :project: hercules

.. doxygenfunction:: parser_get_param_double_array(struct input_params *params, const char *name, int nval, double *values)
   :project: hercules

.. doxygenfunction:: parser_get_param_longlong_array(struct input_params *params, const char *name, int nval, long long *values)
   :project: hercules

.. doxygenfunction:: parser_get_opt_param_char_array(struct input_params *params, const char *name, int nval, char *values)
   :project: hercules

.. doxygenfunction:: parser_get_opt_param_int_array(struct input_params *params, const char *name, int nval, int *values)
   :project: hercules

.. doxygenfunction:: parser_get_opt_param_float_array(struct input_params *params, const char *name, int nval, float *values)
   :project: hercules

.. doxygenfunction:: parser_get_opt_param_double_array(struct input_params *params, const char *name, int nval, double *values)
   :project: hercules

.. doxygenfunction:: parser_get_opt_param_longlong_array(struct input_params *params, const char *name, int nval, long long *values)
   :project: hercules

String array accessors
---------------------------------------------------------------------------------------------------------

.. doxygenfunction:: parser_get_param_string_array(struct input_params *params, const char *name, int *nval, char ***values)
   :project: hercules

.. doxygenfunction:: parser_get_opt_param_string_array(struct input_params *params, const char *name, int *nval, char ***values, int ndef, const char *def[])
   :project: hercules

.. doxygenfunction:: parser_free_param_string_array(int nval, char **values)
   :project: hercules

String helpers
---------------------------------------------------------------------------------------------------------

.. doxygenfunction:: trim_leading(char *s)
   :project: hercules

.. doxygenfunction:: trim_trailing(char *s)
   :project: hercules

.. doxygenfunction:: trim_both(char *s)
   :project: hercules

Implementation notes
---------------------------------------------------------------------------------------------------------

``parser.cc`` also contains file-local helper routines and macro-generated
functions used by the public API above. They are treated as implementation
details here. The comments already present in ``parser.cc`` are available in
the raw Doxygen output, but they are not pulled into this Sphinx page to avoid
including undocumented macro-generated entries.
