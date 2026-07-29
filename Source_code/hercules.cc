//SJL: 10/15 
//HERCULES (Highly eccentric rotating concentric U layers equilibrium structure)
//V1.0
/*
This code calculates the equilibrium structure of a layered gravitationally and rotationally supported body. 
 */
//////////////IN DEVELOPMENT/////////////////
/* LOG:
SJL 10/15: Development begun
SJL 12/15: Development of v1.0 complete
 */
/*
::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
::::::::::::::::::::::::::::::::::::::'''``` ...    `:::::::::::::::::::::
:::::::::::::::::::::::::::::::::''' .,;;!!!!!!!!!!   ::::::::::::::::::::
::::::::::::::::::::'``````````   ;!!''`!!!!!!!!'`,;>  :::::::::::::::::::
::::::::::::::::::'  ,;!!!!!!!!;;;;;;;;!!!''''  -'``.> `::::::::::::::::::
::::::::::::::'``  ;!!!!!!!!!!!!!!!!!!!!',;;' ,;;!!!!' `::::::::::::::::::
:::::::::''`.,;<  !!!!!!!!!!!!!!!!!!!!! `<!! `!!!!!! ,d- ````:::::::::::::
:::::::'  ;<!!!! `!!!!!!!!!!!!!!!!!!!!!!;,``<; `!'`,c$" <!!;; `:::::::::::
::::::  ';!!!!!> `!!!!!!!!!!!!!!!!!!!!!!!!!;,''  ,dP" ;!!!!!!> `::::::::::
::::::.  ;!!!!!- `!!!!!!!!!!!!!!!!!!!!!!!!!!' ,c$P",;!!!!!!!!!! `:::::::::
:::::::  `!!!! ;  <!!!!!!!!!!!!!!!!!!!!!''`,c$$P".'`!!!'...._``! :::::::::
:::::::  !!!!';!>  `<!!!!!!!!!!!!!!!''`.zc$??",;<!>. ' d$$$$$$c  `::::::::
:::::'  ;!!!! <!!!!;, `!!!!!!!!'``_,cc$??" ,c,`'`!!!!; $$$".`?$h  ::::::::
:'' ,;;!!!!!' !!!!!!!'  `!!'`.,c$$$P"" ,cd$$$$$c,`'!!! $$F<$c`?$h ::::::::
' <!!!!!!!'' <!!!!!!' <L.,cc$$??"".zc$$$$$$$$$??$$c.`< $$ $$$r`$$ `:::::::
 !!!'`..,;;;!!!!!!' ,d????""".,cd .,c,,..,..  .z$$$$c, ?$ $PP$ $$ ; `:::::
 `!> !'```'`!!!''    .,zccd$$$$$ ..,,,cC"".,cd$$$$$$$$C $ ?h $ $$ <!  `:::
: `'.' <!!;,  -   : ?$$$$?? <$$$c$$$$$$F.??""""  ;$$$$$$$hd$c.z$$  !!  :::
:::. `-   :::::::'   $??".`.`$$$$$",$$P" nn.'  `,d$$$$$$$?$$$$$$$  `!  :::
::::::::::::::::',dP .r=",d$,`$$$$ d$$cd.`"" ,c$$$$$$$$$$,?$$$$$F. `!  :::
::::::::::::::::. ?$  <c="""" `$$$ $$$$$hc,c$$$$$$$$$$$$$L "?$??,$c ``! `'
:::::::::::::::::. ?$c .. ?.   ?$$ ?$$$$$$$$$$$$$$$$$$$$$$ <.,,c$$$c`! !! 
::::::::::::::::::. "$h $,.,cc, ?$L`$$???$$$$???$$$$$$$$$$L`$$$$$$$$,'!'! 
::::::::::::::::::::. "r<$$$$$$h ?$,$$cc,"$$$$c, `"?$$$$$$$ ?$$$$$$$$, !' 
::::::::::::::::::::::. `$$$$$$$h $$$$""" $$??"   hc$$$$$$$h`$$$$$$$$$ ' `
:::::::::::::::::::::::: `$$$$$$$,`???c$$P"   .:: $$$$$$$$$$ $$$$$$$$$h  !
:::::::::::::::::::::::::. "$$$$$$ccr???".' .::' d$$$$$$$$$F.$$$$$$$$$$h `
:::::::::::::::::::::::::::.`?$$$$L.    ...::' ,d$$$$$$$$$$ d$$$$$$$$$$$h.
::::::::::::::::::::::::::::. `?$$$$$h.`::'' zd$$$$$$$$$$$';$$$$$$$$$$$$$h
::::::::::::::::::::::::::::::. `$$$$?? .,cd$$$$$$$$$$$$$',$$$$$$$$$$$$$$$
::::::::''   _,```''':::::::::::. ?$$$ ?$P"".,$$$$$$$$$$',$$$$$$$$$$$$$$$$
::::'' .,c$$$P ; .;  ;;,,.`````'   `?$h.zc$$$??""""?$$$',$$$$$$$$$$$$$$$$$
:'' ,cd$$$$$",!>;! ;!!!!!' ;<' z$.zh.`?$$$P".zc$$$F,$$',d$$$$$$$$$$$$$$$$$
 ,c$$$$$$$$$ !!>'.. ``!' ;!!',d$$:$$$c,"?$ d$$$$$$c$?',$$$$$$$$$$$$$$$$$$$
d$$$$$$$$$P ;!! ;!!!!  ;!!' c$$$$:$$$$$c," `$$$$$P"",c$$$$$$$$$$$$$$$$$$$$
$$$$$$$$P",!`!! !!!!! ;!' z$$$$$$c$$$$$$$c,. "'.,cc$$$$$$$$$$$$$$$$$$$$$$$
$$$$$$P' <!  !!.'`'' .' ,d$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$
$$$$$" ;!' ;;`'!!!-''  d$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$
$$$?'.!' ;!!!>;;,      $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$
$$P <!' <!!!!!!!! `!!! $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$
$" <! .!!!!!!!!!!, !!!;`$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$
" <' ;!!!!!!!!!!!! `!!!;`$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$
 <' !!!!!!!!!!!!!!! <!!!.`?$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$??
< ;!!!!!!!!!!!!!!!!> <!!!> "$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$P",;;
' !!!!!!!!!!!!!!!!!!> `!!!!; "$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$P",;!!!!
 !!!!!!!!!!!!!!!!!!!!>.'`!!!!; "?$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$P";<!!!''`
*/

#include "header.h"


/**
 * \brief Entry point for the HERCULES executable.
 *
 * \param argc Number of command-line arguments.
 * \param argv Command-line argument values.
 * \return Exit status.
 *
 * \rst
 * The executable entry point parses command-line options, constructs the main
 * ``planet`` and ``parameters`` structures, calls :cpp:func:`initialisation`,
 * and dispatches to the requested ``Main:flag_run_mode``. See Section
 * :ref:`HUG-sec-program-flow`.
 * \endrst
 */
int main(int argc, char **argv)
{

  try {

  std::clock_t start;
  start = std::clock();

  //initialise main variables
  planet p;
  parameters param;

  ////////////////////////////////////////////////
  //Process the command line flags
  
  //First find the level of verbosity so we know what to print
  int flag_verbosity_input=0;
  for (int i = 0; i < argc; i++){
    //std::cout << i << "\t" << argv[i] << std::endl;
   
    //Level of verbosity
    if (strcmp(argv[i],"--verbosity")==0){
      param.flag_verbosity=atoi(argv[i+1]);
      if ((param.flag_verbosity<0)||(param.flag_verbosity>3)){
	std::cout << "\t Unknown verbosity flag. Reverting to maximum verbosity" << std::endl;
	param.flag_verbosity=3;
      }
      flag_verbosity_input=1;
    }
    else if (strcmp(argv[i],"-v")==0){
	param.flag_verbosity=1;
	flag_verbosity_input=1;
      }
    else if (strcmp(argv[i],"-vv")==0){
      //std::cout << "hammer" << std::endl;
      param.flag_verbosity=2;
      flag_verbosity_input=1;
    }
    else if (strcmp(argv[i],"-vvv")==0){
      param.flag_verbosity=3;
      flag_verbosity_input=1;
    }
  }

  //Print the initialization statements and verbosity
  if (param.flag_verbosity!=0){
    std::cout << "HERCULES is running" << std::endl;
    std::cout<< "Verbosity level:\t " << param.flag_verbosity << std::endl;

    std::printf("Other command line inputs \n");
    if (argc==flag_verbosity_input+1){
      std::cout << "\t None" << std::endl;
    }
  }

  //Read in other inputs
  for (int i = 0; i < argc; i++){

     //Input file version
    if ((strcmp(argv[i],"-iv")==0)||(strcmp(argv[i],"--input-version")==0)){
      param.flag_input_version=atoi(argv[i+1]);
      if (param.flag_verbosity!=0){
	std::cout<< "\t Version of input file:\t " << param.flag_input_version << std::endl;
      }
    }
    
    //Input file version
    else if ((strcmp(argv[i],"-if")==0)||(strcmp(argv[i],"--input-file")==0)){
      param.input_file=argv[i+1];
      if (param.flag_verbosity!=0){
	std::cout<< "\t Input file:\t " << param.input_file << std::endl;
      }
    }

    //If also got no verbosity input
    else if ((strcmp(argv[i],"--verbosity")==0)||(strcmp(argv[i],"-v")==0)||(strcmp(argv[i],"-vv")==0)||(strcmp(argv[i],"-vvv")==0)) {

    }

  }

  ////////////////////////////////////////////////
  //read in other parameters and innitialise the body
  initialisation(p, param);

  ////////////////////////////////////////////////
  //Iterate depending on the run mode
  int Ndiv_Xstep=0;
  std::ifstream file_temp2;
  std::string fname_temp=param.output_dir+param.run_name+"_final";
  double Xlast_success=0.0;
  double Xstep=param.Xstep;
  int count_run_mode=0;
  parameters param_temp;
  bool test=1;
  double toll_final=param.toll, xi_toll_final=param.xi_toll;
  double xi_residual_toll_final=param.xi_residual_toll;
  
  switch(param.flag_run_mode)
    {
    case 0: //Find a single equilibrium structure
      {
	if (param.flag_verbosity!=0){
	  std::cout << "Finding single equilibrium structure" << std::endl;
	}
	//Iterate to find the equilibrium structure
	iterate(p,param);

	break;
      }
    case 1: case 2://Run an array of AM or mass (including finding the CoRoL)
      {
	//If selected, use the array tolerances for the first steps of the array calculation before step division
	if (param.flag_array_toll==1){
	  param.toll=param.toll_array;
	  param.xi_toll=param.xi_toll_array;
	  param.xi_residual_toll=param.xi_toll_array;
	}
	
	if (param.flag_verbosity!=0){
	  switch(param.flag_run_mode)
	    {
	    case 1:
	      {
		std::cout << "Finding an array of structure AM" << std::endl;
		break;
	      }
	    case 2:
	      {
		std::cout << "Finding an array of structure Masses" << std::endl;
		break;
	      }
	    }
	  std::cout << "Iteration \t AM [L_EM] \t Mass [M_Earth] \t Ndiv_Xstep" << std::endl;
	}

	//Recover from a failed array calculation using the previous successful structure
	auto recover_failed_array_run = [&](const std::string& failure_message){
	  if (param.flag_verbosity!=0){
	    std::cout << "\t Run failed. Reduce X step and try again? \t"
		      << failure_message << "\t" << p.Ltot_tar/CONST::LEM << "\t"
		      << p.Mtot_tar/CONST::MEarth << std::endl;
	  }

	  //Read in the previous successful run to start from
	  file_temp2.open(fname_temp, std::ios::in | std::ios::binary);
	  if (!file_temp2){
	    // Print an error and exit
	    if (param.flag_verbosity!=0){
	      std::cerr << "Input file " << fname_temp << " unreadable" << std::endl;
	    }
	    std::exit(1);
	  }
	  int temp;
	  file_temp2.read ((char*)&temp, sizeof(int));
	  param_temp.read_binary(file_temp2, temp);
	  p.read_binary(file_temp2, temp, param_temp.thermo_var_output);
	  file_temp2.close();

	  //Just to be sure precompute the various parameters
	  p.precalc_Plegendre();
	  for (int count=0; count<p.Nlayer; ++count){
	    //precompute values
	    p.layers[count].calc_Mbar(p.Plegendre);
	    p.layers[count].calc_M();
	    p.layers[count].precalc_Nbar(p.Plegendre);
	    p.layers[count].precalc_Kbar(p.Plegendre);

	    //body constants
	    p.layers[count].calc_I(p.Plegendre);
	    p.layers[count].calc_Js(p.Plegendre);
	  }
	  p.calc_Mtot();
	  p.calc_Ltot();

	  //Reduce the AM step and try again
	  Ndiv_Xstep+=1;
	  Xstep=Xstep/2.0;

	  //If selected, now use the tolerance desired for the final structure
	  if ((param.flag_array_toll==1)&(Ndiv_Xstep==1)){
	    if (param.flag_verbosity!=0){
	      std::cout << "\t \t Changing to final tolerances" << std::endl;
	    }
	    param.toll=toll_final;
	    param.xi_toll=xi_toll_final;
	    param.xi_residual_toll=xi_residual_toll_final;
	  }
	  //Otherwise, go ahead and reduce the AM step and
	  else{
	    switch(param.flag_run_mode)
	      {
	      case 1:
		{
		  p.Ltot_tar=Xlast_success+Xstep;
		  break;
		}
	      case 2:
		{
		  for(int i=0; i<p.Nmaterial; i++){
		    p.M_materials[i]=p.M_materials[i]*(Xlast_success)/Xlast_success;
		  }
		  p.Mtot_tar=Xlast_success+Xstep;
		  break;
		}
	      }
	  }
	};
	    
	//Loop until you either reach the final X or run out of X subdivisions
	while(test) {
    
	  count_run_mode+=1;
	  if (param.flag_verbosity!=0){
	    std::cout << "Grid #" << count_run_mode <<  "\t" << p.Ltot_tar/CONST::LEM << "\t" << p.Mtot_tar/CONST::MEarth << "\t" << Ndiv_Xstep << std::endl;
	  }

	  //Use try catch to allow for errors
	  try {
	    //Iterate to find the equilibrium structure
	    iterate(p,param);

	    //Check that the calculated structure does not contain non-finite values
	    bool finite_structure=std::isfinite(p.Mtot)&&std::isfinite(p.Ltot)&&
	      std::isfinite(p.omega_rot)&&std::isfinite(p.amax)&&std::isfinite(p.aspect)&&
	      (p.real_rho.size()==static_cast<size_t>(p.Nlayer))&&
	      (p.press.size()==static_cast<size_t>(p.Nlayer))&&
	      (p.dpdr.size()==static_cast<size_t>(p.Nlayer))&&
	      (p.Ulayers.size()==static_cast<size_t>(p.Nlayer))&&
	      (p.layers.size()==static_cast<size_t>(p.Nlayer));
	    for (int count=0; (count<p.Nlayer)&&finite_structure; ++count){
	      finite_structure=std::isfinite(p.real_rho[count])&&std::isfinite(p.press[count])&&
		std::isfinite(p.dpdr[count])&&std::isfinite(p.Ulayers[count])&&
		std::isfinite(p.layers[count].a)&&std::isfinite(p.layers[count].b)&&
		std::isfinite(p.layers[count].rho)&&std::isfinite(p.layers[count].M)&&
		std::isfinite(p.layers[count].Vol)&&std::isfinite(p.layers[count].I)&&
		std::isfinite(p.layers[count].Ibar)&&std::isfinite(p.layers[count].omega)&&
		(p.layers[count].xi.size()==static_cast<size_t>(p.Nmu));
	      for (int ind_mu=0; (ind_mu<p.Nmu)&&finite_structure; ++ind_mu){
		finite_structure=std::isfinite(p.layers[count].xi[ind_mu]);
	      }
	    }
	    if (!finite_structure){
	      throw(5); //Non-finite structure
	    }

	    //Check for common issues
	    if (((std::abs((p.Mtot-p.Mtot_tar)/p.Mtot_tar))>1E-13)
		||((std::abs(p.Ltot-p.Ltot_tar)/(p.Ltot_tar+1))>1E-13)) {
	      //std::cout << std::abs((p.Mtot-p.Mtot_tar)/p.Mtot_tar) << "\t" << std::abs(p.Ltot-p.Ltot_tar)/(p.Ltot_tar+1) << std::endl; 
	      throw(3); //Not converged
		}
	    else if ((((*std::min_element(p.press.begin(), p.press.end())-p.pmin)/p.pmin)>param.toll)||((std::abs((p.layers.at(0).omega-p.omega_rot)/(1+p.omega_rot))>=1E-13))) {
	      throw(4); //Above CoRoL
		}
	    else {

	      //If it works then print the final structure
	      std::ostringstream name;
	      switch(param.flag_naming)
		{
		case 0:
		  {
		    switch(param.flag_run_mode)
		      {
		      case 1:
			{
			  name << param.run_name_base << "_L" << p.Ltot_tar/CONST::LEM;
			  break;
			}
		      case 2:
			{
			  name << param.run_name_base << "_M" << p.Mtot_tar/CONST::MEarth;
			  break;
			}
		      }
			   
		    param.run_name=name.str();
		    break;
		  }
		case 1:
		  {
		    name << param.run_name_base << "_L" << p.Ltot_tar/CONST::LEM <<  "_N"  << p.Nlayer << "_Nm" << p.Nmu << "_k" << p.kmax << "_f" << param.flag_start << param.flag_Mconc << param.flag_Lconc << "_p" << p.pmin/1E5 << "_l" << param.omega_param[0] << "_" << param.omega_param[1] << "_" << param.omega_param[2]  ;
		    param.run_name=name.str();
		    break;
		  }
		}

	      p.calc_Mout();
	      p.calc_Lout();
	      p.calc_Js();
      write_binary_structure(p, param, "final", param.flag_output_format,true);

	      //And record where that is
	      fname_temp=param.output_dir+param.run_name+"_final";

	      //And step up the AM/mass
	      switch(param.flag_run_mode)
		{
		case 1:
		  {
		    Xlast_success=p.Ltot_tar;
		    p.Ltot_tar=p.Ltot_tar+Xstep;
		    break;
		  }
		case 2:
		  {
		    Xlast_success=p.Mtot_tar;
		    for(int i=0; i<p.Nmaterial; i++){
		      p.M_materials[i]=p.M_materials[i]*(p.Mtot_tar+Xstep)/p.Mtot_tar;
		    }
		    p.Mtot_tar=p.Mtot_tar+Xstep;
		    break;
		  }
		}

	      
	    }

	  }
	  
	  catch (const EOS_bounds_error& error){
	    recover_failed_array_run(error.what());
	  }
	  catch (const iteration_convergence_error& error){
	    recover_failed_array_run(error.what());
	  }
	  catch (const std::domain_error& error){
	    //Treat an invalid numerical trial structure as a failed array step
	    recover_failed_array_run(error.what());
	  }
	  catch (int flag_catch){
	    recover_failed_array_run(std::to_string(flag_catch));
	  }

	  //Check the test condition
	  switch(param.flag_run_mode)
	    {
	    case 1:
	      {
		test=((((std::signbit(Xstep)==0)&&(((p.Ltot-param.Xfinal)/(1+param.Xfinal))<-1E-13))||((std::signbit(Xstep)==1)&&(((param.Xfinal-p.Ltot)/(1+param.Xfinal))<-1E-13)))&&(Ndiv_Xstep<=param.Ndiv_Xstep));
		  break;
	      }
	    case 2:
	      {
		test=((((std::signbit(Xstep)==0)&&(((p.Mtot-param.Xfinal)/(param.Xfinal))<-1E-13))||((std::signbit(Xstep)==1)&&(((param.Xfinal-p.Mtot)/(param.Xfinal))<-1E-13)))&&(Ndiv_Xstep<=param.Ndiv_Xstep));
		  break;
	      }
	    }
	  
	}
	
      }
      break;
    }

    

  if (param.flag_verbosity!=0){
    std::cout<< "HERCULES run complete" << std::endl;

    std::cout << "run time (s) " << (std::clock() - start) / (double)(CLOCKS_PER_SEC)  << std::endl;
  }



    return 0;
  }
  catch (const EOS_bounds_error& error){
    std::cerr << "HERCULES EOS error: " << error.what() << std::endl;
    return 1;
  }
  catch (const std::exception& error){
    std::cerr << "HERCULES error: " << error.what() << std::endl;
    return 1;
  }
}
