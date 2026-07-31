//SJL 11/15
/*
Functions to write data from HERCULES code
 */

#include "header.h"

////////////////////////////////////////////////////////////////////
/*
Function that reads in the input from the HERCULES input file.
This function also defines the length of the vectors
*/
void read_input(planet& p, parameters& param)
{
  if (param.flag_verbosity!=0){
    std::cout << "\t Reading input file " <<  std::endl;
  }
  
  std::vector<double> material_amax;
  int temp_int=0;
  switch(param.flag_input_version)
    {
      //////////////////////////////////////////
    //Original read in function
    case 1: {
      
      //define the input file
      std::ifstream input(param.input_file);

      //Exit if couldn't open the input file stream for reading
      if (!input){
	// Print an error and exit
	if (param.flag_verbosity!=0){
	  std::cerr << "Input file " << param.input_file << " unreadable" << std::endl;
	}
	std::exit(1);
      }
      
      //Define a throw away string and the delimiter dividing input sections
      std::string temp("temp");
      std::string delimiter("#");
  
  
      //read header lines
      while (delimiter.compare(temp.substr(0,1)) != 0)
	{
	  input >> temp;
	}
  
      //////////////////////////////////////////////////
      //Read in run properties
      input >> temp >> temp >> param.run_name_base;
      getline(input, temp);
      input >> temp >> temp >> param.nint_max;
      getline(input, temp);
      input >> temp >> temp >> param.toll;
      getline(input, temp);
      input >> temp >> temp >> param.xi_nint_max;
      getline(input, temp);
      input >> temp >> temp >> param.xi_toll;
      getline(input, temp);
      //The legacy input format has no separate shape residual tolerance
      param.xi_residual_toll=param.xi_toll;
      input >> temp >> temp >> param.dxi;
      getline(input, temp);
      input >> temp >> temp >> param.flag_start;
      getline(input, temp);
      input >> temp >> temp >> param.start_file;
      getline(input, temp);
      input >> temp >> temp >> param.flag_Mconc;
      getline(input, temp);
      input >> temp >> temp >> param.flag_Lconc;
      getline(input, temp);

      //Read the vector of rotational profile paramters
      param.omega_param.resize(3);
      double temp_doub; //define temporary arrays to read vectors 
			    input >> temp >> temp >> temp; //read input definition
      //Loop to read in each item of vector
      for (int count=0; count < 3; ++count) 
	{
	  input >> temp_doub >> temp;
	  param.omega_param.at(count)=temp_doub;
	}
      getline(input, temp);

      //Continue reading run properties
      input >> temp >> temp >> param.flag_iter_print;
      getline(input, temp);

      //std::cout << param.xi_nint_max << "\t" << param.xi_toll << "\t" <<param.dxi << "\t" << param.flag_start << std::endl;
  
      //more header files
      while (delimiter.compare(temp.substr(0,1)) != 0){
	input >> temp;
      }
      /////////////////////////////////////////////////
      //Read in planet properties
      input >> temp >> temp >> p.aspect;
      getline(input, temp);
      input >> temp >> temp >> p.Nlayer;
      getline(input, temp);
      input >> temp >> temp >> p.Nmaterial;
      getline(input, temp);
  
      //Read the vector of layer numbers
      int temp_int; //define temporary arrays to read vectors 
			p.material_lay.resize(p.Nmaterial);
      input >> temp >> temp >> temp; //read input definition
      //Loop to read in each item of vector
      for (int count=0; count < p.Nmaterial; ++count) 
	{
	  input >> temp_int >> temp;
	  p.material_lay.at(count)=temp_int;
	}
      getline(input, temp);
  
      //Test whether the number of layers defined correctly
      temp_int = std::accumulate(p.material_lay.begin(), p.material_lay.end(), 0);
      if (temp_int!=p.Nlayer){
	// Print an error and exit
	std::cerr << "Error in input. Number of layers inconsistent" << std::endl;
	std::cerr << "Nlayers given " << p.Nlayer << ". Nmaterial_lay total " << temp_int << std::endl;
	std::exit(1);
      }

      //Read the vector of max layer radii
      material_amax.resize(p.Nmaterial);
      input >> temp >> temp >> temp; //read input definition
      //Loop to read in each item of vector
      for (int count=0; count < p.Nmaterial; ++count) 
	{
	  input >> temp_doub >> temp;
	  material_amax.at(count)=temp_doub;
	}
      getline(input, temp);
      p.amax=material_amax.at(0);

  
      //Read in the EOS files for materials and initialise EOS classes
      std::string file_name; //define temporary arrays to read vectors 
				 p.materials.resize(p.Nmaterial);
      input >> temp >> temp >> temp; //read input definition
      //Loop to read in each item of vector
      for (int count=0; count < p.Nmaterial; ++count) 
	{
	  input >> file_name  >> temp;
	  p.materials.at(count).flag_EOS=0;
	  p.materials.at(count).read_EOSfile(file_name,"");
	}
      getline(input, temp);
  
      //Read the vector of material masses
      p.M_materials.resize(p.Nmaterial);
      input >> temp >> temp >> temp; //read input definition
      //Loop to read in each item of vector
      for (int count=0; count < p.Nmaterial; ++count) 
	{
	  input >> temp_doub >> temp;
	  p.M_materials.at(count)=temp_doub;
	}
      getline(input, temp);

      //Read in the refference density
      input >> temp >> temp >> p.ref_rho;
      getline(input, temp);

      //sum over the material layers to find the total mass
      //Note this is only provisional
      p.Mtot=VecDoub::VecSum(p.M_materials);
      p.Mtot_tar=p.Mtot;
  
  
      //Continue reading planet properties
      input >> temp >> temp >> p.kmax;
      getline(input, temp);
      input >> temp >> temp >> p.Nmu;
      getline(input, temp);
  
      //continue reading planet properties
      input >> temp >> temp >> p.omega_rot;
      getline(input, temp);
      input >> temp >> temp >> p.Ltot;
      getline(input, temp);
      input >> temp >> temp >> p.pmin;

      //set the target Ltot
      p.Ltot_tar=p.Ltot;

      
      //Close file
      input.close();
      if (param.flag_verbosity!=0){
	std::cout << "\t Input file read successful" <<std::endl;
      }

      break;
    }
     
      //////////////////////////////////////////
    //New read in function 9/22 based on SWIFT YAML read format
    case 2:
      {
	//Variables needed for parsing
	std::vector<char> temp_char(1000);
	char** matrix=nullptr;
	int temp_Nfiles=0;
	std::vector<int> temp_int_arr;
	int temp_flag_found=0;
	std::vector<double> temp_dbl_arr(3,0.0);
	std::string temp_str;
	
	//Initialize the parser structure
	std::unique_ptr<input_params> iparams_owner=std::make_unique<input_params>();
	input_params *iparams=iparams_owner.get();
	
	//Read the input file into the parser
	parser_read_file(param.input_file.c_str(), iparams);

	//MAIN
	//Single, non-grouped params
	param.flag_version=parser_get_opt_param_int(iparams, "Main:flag_version",1);
	param.flag_subversion=parser_get_opt_param_int(iparams, "Main:flag_subversion",0);
	param.flag_run_mode=parser_get_opt_param_int(iparams, "Main:flag_run_mode",0);
	//std::cout << "input file readin " << param.flag_version << "\t" << param.flag_subversion << "\t" << param.flag_run_mode << std::endl;
	

	//Output options
	parser_get_opt_param_string(iparams, "Output:run_name_base",temp_char.data(),"HERCULES");
	param.run_name_base=std::string(temp_char.data());
	param.flag_naming=parser_get_opt_param_int(iparams, "Output:flag_naming",1);
	param.flag_output_format=parser_get_opt_param_int(iparams, "Output:flag_output_format",1);
	parser_get_opt_param_string(iparams, "Output:output_dir",temp_char.data(),"Output");
	temp_str = std::string(temp_char.data());
	param.output_dir=temp_str;
	if (param.output_dir.back()!=std::string("/").back()){ //Make sure the last character is a /
	  param.output_dir.append("/");
	}
	param.flag_iter_print=parser_get_opt_param_int(iparams, "Output:flag_iter_print",0);
	
	//Read in the thermo output flags and allocate
	std::string defalt="None";
	parser_get_opt_param_string(iparams, "Output:thermo_var_output",temp_char.data(),"None");
	temp_str=std::string(temp_char.data());
	
	if (temp_str!=defalt){
	  temp_str.erase(0, 1);
	  temp_str.erase(temp_str.length()-1, temp_str.length());

	  size_t pos = 0;
	  std::string token;
	  std::string delimiter=",";
	  std::string::iterator end_pos;
	  int count=0;
	  pos = temp_str.find(delimiter);
	  while ((pos=temp_str.find(delimiter)) != std::string::npos) {
	    param.thermo_var_output.resize(param.thermo_var_output.size()+1);
	    token = temp_str.substr(0, pos);
	    token.erase(std::remove_if(token.begin(), token.end(), isspace), token.end());
	    param.thermo_var_output[count]=token;
	    temp_str.erase(0, pos + delimiter.length());
	    ++count;
	  }
	  param.thermo_var_output.resize(param.thermo_var_output.size()+1);
	  temp_str.erase(std::remove_if(temp_str.begin(), temp_str.end(), isspace), temp_str.end());
	  param.thermo_var_output[count]=temp_str;

	  // std::cout << "Did it work" << std::endl;
	  // for (int count=0;count<param.thermo_var_output.size();++count){
	  //   std::cout << param.thermo_var_output[count] << std::endl;
	  // }
	
	}
	else {
	  param.thermo_var_output.resize(1);
	  param.thermo_var_output[0]=defalt;
	}

	
	//Iteration options
	param.nint_max=parser_get_opt_param_int(iparams, "Iteration:nint_max",100);
	param.toll=parser_get_opt_param_double(iparams, "Iteration:toll",1E-10);
	param.xi_nint_max=parser_get_opt_param_int(iparams, "Iteration:xi_nint_max",100);
	param.xi_toll=parser_get_opt_param_double(iparams, "Iteration:xi_toll",1E-12);
	param.xi_residual_toll=parser_get_opt_param_double(iparams, "Iteration:xi_residual_toll",param.xi_toll);
	if ((!std::isfinite(param.xi_residual_toll))||(param.xi_residual_toll<=0.0)){
	  throw std::domain_error("Iteration:xi_residual_toll must be finite and positive");
	}
	param.dxi=parser_get_opt_param_double(iparams, "Iteration:dxi",1E-2);
	param.flag_Mconc=parser_get_opt_param_int(iparams, "Iteration:flag_Mconc",0);
	param.flag_Lconc=parser_get_opt_param_int(iparams, "Iteration:flag_Lconc",0);
	//Omega params //Deprecated
	temp_flag_found=parser_get_opt_param_double_array(iparams, "Iteration:omega_param", 3,temp_dbl_arr.data());
	param.omega_param.resize(3);
	if (temp_flag_found==1){
	  for (int i=0;i<3; i++){
	    param.omega_param[i]=temp_dbl_arr[i];
	    //std::cout << param.omega_param[i] << std::endl;
	  }
	}

	//Initialization options
	param.flag_start=parser_get_opt_param_int(iparams, "Initialization:flag_start",0);
	param.flag_force_relayer=parser_get_opt_param_int(
	  iparams, "Initialization:flag_force_relayer",0);
	if ((param.flag_force_relayer!=0)&&(param.flag_force_relayer!=1)){
	  throw std::domain_error(
	    "Initialization:flag_force_relayer must be 0 or 1");
	}
	//Read the start file if it is present without creating an empty parser default
	temp_flag_found=parser_does_param_exist(iparams, "Initialization:start_file");
	if (temp_flag_found==1){
	  parser_get_param_string(iparams, "Initialization:start_file",temp_char.data());
	  param.start_file=std::string(temp_char.data());
	}
	else {
	  param.start_file.clear();
	}
	//A start file must be given when initialization from a previous structure is selected
	if ((param.flag_start==1)&&(param.start_file.empty())){
	  throw std::domain_error("Initialization:start_file must be specified when Initialization:flag_start=1");
	}
	param.flag_format_start_file=parser_get_opt_param_int(iparams, "Initialization:flag_format_start_file",1);
	p.aspect=parser_get_opt_param_double(iparams, "Initialization:aspect_init",1.0);

	//Planet options
	//Number of layers and materials
	p.Nlayer=parser_get_opt_param_int(iparams, "Planet:Nlayers",0);
	if ((param.flag_start!=1)&(p.Nlayer==0)){
	  std::cout << "Number of layers not specfied. \nExiting." << std::endl;
	  std::exit(1);
	}
	p.Nmaterial=parser_get_opt_param_int(iparams, "Planet:Nmaterial",0);
	if ((param.flag_start!=1)&(p.Nmaterial==0)){
	  std::cout << "Number of materials not specfied. \nExiting." << std::endl;
	  std::exit(1);
	}
	//Number of layers in materials
	temp_int_arr.assign(p.Nmaterial,0);
	temp_flag_found=parser_get_opt_param_int_array(iparams, "Planet:material_lay", p.Nmaterial,temp_int_arr.data());
	if ((param.flag_start!=1)&(temp_flag_found!=true)){
	  std::cout << "Number of layers in materials not specfied. \nExiting." << std::endl;
	  std::exit(1);
	}
	else if (std::accumulate(temp_int_arr.begin(), temp_int_arr.end(), temp_int)!=p.Nlayer){
	  std::cout << "Number of layers in materials not equal to total number of layers.\t" <<  std::accumulate(temp_int_arr.begin(), temp_int_arr.end(), temp_int) << "\t"  << p.Nlayer << "\nExiting." << std::endl;
	  std::exit(1);
	}
	else {
	  p.material_lay.resize(p.Nmaterial);
	  for (int i=0;i<p.Nmaterial; i++){
	    p.material_lay[i]=temp_int_arr[i];
	  }
	}
	//p.amax
	temp_dbl_arr.assign(p.Nmaterial,0.0);
	temp_flag_found=parser_get_opt_param_double_array(iparams, "Initialization:material_amax_init", p.Nmaterial,temp_dbl_arr.data());
	if ((param.flag_start!=1)&(temp_flag_found!=true)){
	  std::cout << "Initial outer radius of materials not specfied. \nExiting." << std::endl;
	  std::exit(1);
	}
	else {
	  material_amax.resize(p.Nmaterial);
	  for (int i=0;i<p.Nmaterial; i++){
	    material_amax[i]=temp_dbl_arr[i];
	  }
	  p.amax=material_amax[0];
	}
	// EOS flags
	temp_int_arr.assign(p.Nmaterial,0);
	temp_flag_found=parser_get_opt_param_int_array(iparams, "Planet:material_flag_EOS", p.Nmaterial,temp_int_arr.data());
	p.materials.resize(p.Nmaterial);
	for (int i=0;i<p.Nmaterial; i++){
	  p.materials.at(i).flag_EOS=temp_int_arr[i];
	}
	// Standard EOS files
	matrix=nullptr;
	temp_Nfiles=0;
	parser_get_param_string_array(iparams,"Planet:EOS_files_std",&temp_Nfiles,&matrix);
	//Check that one standard EOS file is specified for each material
	if (temp_Nfiles!=p.Nmaterial){
	  parser_free_param_string_array(temp_Nfiles,matrix);
	  throw std::domain_error("Number of standard EOS files does not equal number of materials");
	}
	//Record the standard EOS file for each material
	for (int i=0;i<p.Nmaterial; i++){
	  p.materials.at(i).std_fname=std::string(matrix[i]);
	}
	//Free the string array allocated by the parser
	parser_free_param_string_array(temp_Nfiles,matrix);
	matrix=nullptr;

	//Extended EOS files
	//Use an empty file name for each material if no extended files are specified
	std::vector<const char*> temp_def(p.Nmaterial,"");
	temp_Nfiles=p.Nmaterial;
	temp_flag_found=parser_get_opt_param_string_array(iparams,"Planet:EOS_files_ext",&temp_Nfiles,&matrix,p.Nmaterial,temp_def.data());
	//Check that one extended EOS file is specified for each material
	if (temp_Nfiles!=p.Nmaterial){
	  parser_free_param_string_array(temp_Nfiles,matrix);
	  throw std::domain_error("Number of extended EOS files does not equal number of materials");
	}
	//Record the extended EOS file for each material
	if (temp_flag_found==1){
	  for (int i=0;i<p.Nmaterial; i++){
	    p.materials.at(i).ext_fname=std::string(matrix[i]);
	  }
	}
	else {
	  for (int i=0;i<p.Nmaterial; i++){
	    p.materials.at(i).ext_fname="";
	  }
	}
	//Free the string array allocated by the parser
	parser_free_param_string_array(temp_Nfiles,matrix);
	matrix=nullptr;

	//Read in EOS
	for (int i=0;i<p.Nmaterial; i++){
	  p.materials.at(i).read_EOSfile(p.materials.at(i).std_fname,p.materials.at(i).ext_fname);
	}
	
	// Thermal profile flags
	p.thermo_profiles.resize(p.Nmaterial);
	temp_int_arr.assign(p.Nmaterial,0);
	temp_flag_found=parser_get_opt_param_int_array(iparams, "Planet:flag_thermo_profile", p.Nmaterial,temp_int_arr.data());
	if (temp_flag_found==1){
	  for (int i=0;i<p.Nmaterial; i++){
	    p.thermo_profiles.at(i).flag_type=temp_int_arr[i];
	  }
	}
	else {
	  for (int i=0;i<p.Nmaterial; i++){
	    p.thermo_profiles.at(i).flag_type=0;
	  }
	}
	
	// Record thermo profile files (if required) and read in
	temp_Nfiles=p.Nmaterial;
	temp_flag_found=parser_get_opt_param_string_array(iparams,"Planet:thermo_profile_files",&temp_Nfiles,&matrix,p.Nmaterial,temp_def.data());
	//Check that one thermal profile file is specified for each material
	if (temp_Nfiles!=p.Nmaterial){
	  parser_free_param_string_array(temp_Nfiles,matrix);
	  throw std::domain_error("Number of thermal profile files does not equal number of materials");
	}
	//Record the thermal profile files and read those that are required
	for (int i=0;i<p.Nmaterial; i++){
	  p.thermo_profiles.at(i).file_name=std::string(matrix[i]);
	  if (p.thermo_profiles.at(i).flag_type==1){
	    //Check that a file is specified for an M-S thermal profile
	    if (p.thermo_profiles.at(i).file_name.empty()){
	      parser_free_param_string_array(temp_Nfiles,matrix);
	      throw std::domain_error("Thermal profile file not specified for flag_thermo_profile=1");
	    }
	    p.thermo_profiles.at(i).read_ascii();
	  }
	}
	//Free the string array allocated by the parser
	parser_free_param_string_array(temp_Nfiles,matrix);
	matrix=nullptr;
	
	//Layer masses
	temp_dbl_arr.assign(p.Nmaterial,0.0);
	temp_flag_found=parser_get_opt_param_double_array(iparams, "Planet:Mass", p.Nmaterial,temp_dbl_arr.data());
	if ((param.flag_start!=1)&(temp_flag_found!=true)){
	  std::cout << "Mass of layers not specfied. \nExiting." << std::endl;
	  std::exit(1);
	}
	else {
	  p.M_materials.resize(p.Nmaterial);
	  for (int i=0;i<p.Nmaterial; i++){
	    p.M_materials[i]=temp_dbl_arr[i];
	  }
	  p.Mtot=std::accumulate(p.M_materials.begin(),p.M_materials.end(),0.0);
	  p.Mtot_tar=std::accumulate(p.M_materials.begin(),p.M_materials.end(),0.0);
	}
	//Ref_rho, kmax, Nmu
	p.ref_rho=parser_get_opt_param_double(iparams, "Planet:ref_rho",1.0E3);
	p.kmax=parser_get_opt_param_int(iparams, "Planet:kmax",10);
	p.Nmu=parser_get_opt_param_int(iparams, "Planet:Nmu",100);

	//omega_rot, Ltot
	p.omega_rot=parser_get_opt_param_double(iparams, "Planet:omega_rot",0.0);
	p.Ltot=parser_get_opt_param_double(iparams, "Planet:Ltot",0.0);
	p.Ltot_tar=p.Ltot;

	//pmin
	p.pmin=parser_get_opt_param_double(iparams, "Planet:pmin",1E5);

	
	//Options for calculating an array of planets
	param.Xfinal=parser_get_opt_param_double(iparams, "Planet_array_calc:Xfinal",0.0);
	param.Xstep=parser_get_opt_param_double(iparams, "Planet_array_calc:Xstep",0.0);
	param.Ndiv_Xstep=parser_get_opt_param_int(iparams, "Planet_array_calc:Ndiv_Xstep",5);
	param.flag_array_toll=parser_get_opt_param_int(iparams, "Planet_array_calc:flag_array_toll",0);
	param.toll_array=parser_get_opt_param_double(iparams, "Planet_array_calc:toll_array",param.toll);
	param.xi_toll_array=parser_get_opt_param_double(iparams, "Planet_array_calc:xi_toll_array",param.xi_toll);

	
      
	//Close file
	if (param.flag_verbosity!=0){
	  std::cout << "\t Input file read successful" <<std::endl;
	}
	
	

	break;
      }
    }
  
  
  //test that the number of angular points is sufficient
  if (p.Nmu<(2.0*p.kmax)){
    // Print an error and exit
    std::cerr << "Error in input. Too few angular points" << std::endl;
    std::cerr << "Nmu given " << p.Nmu << ". Min Nmu needed " << 2.0*p.kmax << std::endl;
    std::exit(1);
  }
  
  ////////////////////////////////////////////////
  //Set up the full run name
  std::ostringstream name;
  switch(param.flag_naming)
    {
    case 0: //Take the given name (unless doing a series of runs)
      {
	switch(param.flag_run_mode)
	  {
	  case 0:
	    {
	      param.run_name=param.run_name_base;
	      break;
	    }
	  case 1:
	    {
	      name << param.run_name_base << "_L" << p.Ltot_tar/CONST::LEM;
	      param.run_name=name.str();
	      break;
	    }
	  case 2:
	    {
	      name << param.run_name_base << "_M" << p.Mtot_tar/CONST::MEarth;
	      param.run_name=name.str();
	      break;
	    }
	  }
	break;
      }
    case 1:
      {
	
	name << param.run_name_base << "_L" << p.Ltot_tar/CONST::LEM <<  "_N"  << p.Nlayer << "_Nm" << p.Nmu << "_k" << p.kmax << "_f" << param.flag_start << param.flag_Mconc << param.flag_Lconc << "_p" << p.pmin/1E5 << "_l" << param.omega_param[0] << "_" << param.omega_param[1] << "_" << param.omega_param[2]  ;
	
	param.run_name=name.str();
	
	break;
      }
    default:
      {
	if (param.flag_verbosity!=0){
	  std::cout << "Unknown flag_naming. Exiting" <<std::endl;
	}
	std::exit(1);
	break;
      }
    }
  if (param.flag_verbosity!=0){
    std::cout << "\t Run name: " << param.run_name << std::endl;
  }
  //std::cout << param.run_name.length() << std::endl;
  
  ////////////////////////////////////////////////
  //Set up the rest of the planet etc.
  //Redefine the length of the vectors we haven't set yet
  p.layers.resize(p.Nlayer);
  p.real_rho.resize(p.Nlayer);
  p.press.resize(p.Nlayer);
  p.dpdr.resize(p.Nlayer);
  p.mu.resize(p.Nmu);
  p.Ulayers.resize(p.Nlayer);
  p.Mint_material.resize(p.Nlayer);
  p.Mout.resize(p.Nlayer);
  p.Lout.resize(p.Nlayer);
  p.Js.resize(p.kmax+1);

  
  //Define the array of material flags by looping over materials
  p.flag_material.resize(p.Nlayer);
  int ind=0;
  for (int i=0; i < p.Nmaterial; ++i) {
    for (int j=0; j < p.material_lay.at(i); ++j) {
      p.flag_material.at(ind)=i;
      ++ind;
    }
  }
  
  //Loop over the layers to define the size of layer vectors
  for (int count=0; count < p.Nlayer; ++count){
    p.layers[count].xi.resize(p.Nmu);
    p.layers[count].Js.resize(p.kmax+1);
    p.layers[count].Nbar_mu.resize(p.kmax+1);
    p.layers[count].Kbar_mu.resize(p.kmax+1);
    p.layers[count].Nbar_integrand.resize(p.kmax+1);
    p.layers[count].Kbar_integrand.resize(p.kmax+1);
    for (int k=0; k<(p.kmax+1); ++k){
      p.layers[count].Nbar_integrand[k].resize(p.Nmu);
      p.layers[count].Kbar_integrand[k].resize(p.Nmu);
      p.layers[count].Nbar_mu[k].resize(p.Nmu);
      p.layers[count].Kbar_mu[k].resize(p.Nmu);
    }	
  }


  //Assign the radii of the outermost layers in each material 
      temp_int=0;
  for (int count=0; count<p.Nmaterial; ++count){
    p.layers[temp_int].a=material_amax[count];
    temp_int+=p.material_lay[count];
  }

  

  //Set the size of the precompute Plegendre vector
  p.Plegendre.resize(p.kmax+1);
  for (int i=0; i<(p.kmax+1); ++i){
    p.Plegendre[i].resize(p.Nmu);
  }

  
  
}


////////////////////////////////////////////////////////////////////
/* Function to write the structure to a binary file that can be read in to plotting routines or in as a restart file */
void write_binary_structure(planet& p, parameters& params, std::string fileID,
			    int flag_file_format, bool flag_final_EOS)
{
  //Define standard file name
  
  
  //Open the file
  std::ofstream file;
  file.open (params.output_dir+params.run_name+"_"+fileID, std::ios::out | std::ios::binary);

  //Write the output format (not if using original output format)
  if (flag_file_format!=0){
    file.write ((char*)&params.flag_output_format, sizeof (int));
  }
    
  
  //Write the 'header' information
  params.write_binary(file, params.flag_output_format);

  //Write the structure (note some things not printed)
  p.write_binary(file, params.flag_output_format,params.thermo_var_output,
		 flag_final_EOS,params.flag_verbosity);
  
  file.close();
  
}

////////////////////////////////////////////////////////////////////
/* Function to read a structure from a binary file */
void read_binary_structure(planet& p, parameters& params, std::string file_name, int flag_file_format)
{
  
  //Open the file
  std::ifstream file;
  file.open (file_name, std::ios::in | std::ios::binary);

  if (!file){
    // Print an error and exit
    std::cerr << "Input binary start file unreadable" << std::endl;
    std::exit(1);
  }

  //if the flag_file_format is !=0 then get the input type from the file itself
  if (flag_file_format!=0){
    int temp;
    file.read ((char*)&temp, sizeof (int));
    if ((temp!=flag_file_format)&&(params.flag_verbosity!=0)){
      std::cout << "\t File format type specified is not the same as selected file. Using file-specified format: " << temp << std::endl;
    }
    flag_file_format=temp;
  }
  
  
  //read the parameters
  params.read_binary(file, flag_file_format);

  //Allocate some parameters that don't exist in some read options
  if (flag_file_format==0){
    params.thermo_var_output.resize(1);
    params.thermo_var_output[0]="None";
  }
  
  // //read the planet
  p.read_binary(file, flag_file_format, params.thermo_var_output);

    
  file.close();

  
}
