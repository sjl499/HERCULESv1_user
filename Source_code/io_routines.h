//SJL: 11/15
/**
 * \file io_routines.h
 * \brief Input and output routines for the HERCULES code.
 */

#ifndef HERCULES_IO_H
#define HERCULES_IO_H

/**
 * \brief Function to read the HERCULES parameter file and allocate run structures.
 *
 * \param[in,out] p Planet structure populated from the parameter file.
 * \param[in,out] param Parameters structure containing ``input_file``,
 * ``flag_input_version``, and ``flag_verbosity`` on entry. The routine
 * populates the run, initialization, output, iteration, and planet-array
 * options.
 *
 * \rst
 * ``param.flag_input_version`` selects the input format:
 *
 * 1: legacy v1 input format.
 *
 * 2: modified YAML format described in Section :ref:`HUG-sec-input`.
 *
 * The routine also constructs ``param.run_name`` from ``param.flag_naming``
 * and allocates the planet and layer arrays once ``p.Nlayer``,
 * ``p.Nmaterial``, ``p.Nmu``, and ``p.kmax`` have been read. It exits if
 * required values or input files are missing or inconsistent.
 * \endrst
 */
void read_input(planet& p, parameters& param);

/**
 * \brief Function to write a full HERCULES structure to a binary file.
 *
 * \param[in] p Planet structure to write.
 * \param[in] params Parameters for the run and binary output.
 * \param[in] fileID String appended to ``params.run_name`` to form the output
 * file name.
 * \param[in] flag_file_format Binary file format flag. Use 0 for the legacy
 * v1-compatible format, which does not write a stored format identifier. Use
 * the same non-zero value as ``params.flag_output_format`` for later formats,
 * which write the format identifier at the start of the file.
 * \param[in] flag_final_EOS If true, require all EOS output calculations to
 * have unique in-range interpolation brackets.
 *
 * \rst
 * The output file is written to ``params.output_dir`` with the name
 * ``params.run_name`` + ``"_"`` + ``fileID``. The directory must already
 * exist. The full structure file contains the parameter block followed by the
 * planet structure, and the planet writer calls the class-specific binary
 * writers for layers, materials, and thermal profiles. See Section
 * :ref:`HUG-sec-output`.
 * \endrst
 */
void write_binary_structure(planet& p, parameters& params, std::string fileID,
			    int flag_file_format, bool flag_final_EOS);

/**
 * \brief Function to read a full HERCULES structure from a binary file.
 *
 * \param[in,out] p Planet structure to populate from the binary file.
 * \param[in,out] params Parameters structure to populate from the binary file.
 * \param[in] file_name Name of the binary structure file to read.
 * \param[in] flag_file_format Binary file format flag. Use 0 for the legacy
 * v1-compatible format, which has no stored format identifier. For later
 * formats, pass the expected format; the routine reads the stored format
 * identifier from the file and uses that value for the remaining read.
 *
 * \rst
 * If the stored format identifier differs from the supplied non-zero
 * ``flag_file_format``, HERCULES prints a warning when verbosity is enabled
 * and then uses the stored value. Legacy format 0 files must be identified by
 * the caller because they do not contain this leading format identifier. See
 * Section :ref:`HUG-sec-output`.
 * \endrst
 */
void read_binary_structure(planet& p, parameters& params, std::string file_name, int flag_file_format);


#endif
