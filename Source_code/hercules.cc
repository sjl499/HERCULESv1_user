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


int main(int argc, char **argv)
{

  std::clock_t start;
  start = std::clock();

  //initialise main variables
  planet p;
  parameters param;
  std::cout << "HERCULES is running" << std::endl;

  //Process the command line flags
  std::printf("Command line inputs \n");
  for (int i = 0; i < argc; i++){
    //Input file version
    if ((strcmp(argv[i],"-iv")==0)||(strcmp(argv[i],"--input-version")==0)){
      param.flag_input_version=atoi(argv[i+1]);
      std::cout<< "\t Version of input file:\t " << param.flag_input_version << std::endl;
    }
    
    //Input file version
    else if ((strcmp(argv[i],"-if")==0)||(strcmp(argv[i],"--input-file")==0)){
      param.input_file=argv[i+1];
      std::cout<< "\t Input file:\t " << param.input_file << std::endl;
    }
    
    //Level of verbosity
    else if (strcmp(argv[i],"-v")==0){
	param.flag_verbosity=1;
	std::cout<< "\t Verbosity level:\t1" << std::endl;
      }
    else if (strcmp(argv[i],"-vv")==0){
      param.flag_verbosity=1;
      std::cout<< "\t Verbosity level:\t2" << std::endl;
    }
    else if (strcmp(argv[i],"-vvv")==0){
      param.flag_verbosity=1;
      std::cout<< "\t Verbosity level:\t3" << std::endl;
    }
    else if (strcmp(argv[i],"--verbosity")==0){
      param.flag_verbosity=atoi(argv[i+1]);
      if ((param.flag_verbosity<0)||(param.flag_verbosity>3)){
	std::cout << "\t Unknown verbosity flag. Reverting to maximum verbosity" << std::endl;
	param.flag_verbosity=3;
      }
      else {
	std::cout<< "\t Verbosity level:\t " << param.flag_verbosity << std::endl;
      }
    }
    else {
      std::cout << "\t None" << std::endl;
    }

  }
  

  //read in other parameters and innitialise the body
  initialisation(p, param);
  std::cout <<std::endl;
  

  // XXXXXXX
  //Temporary definitions for development of CoRoL finding before read in functions can be improved
  p.Ltot_tar=CONST::LEM*1.2;
  p.Ltot=CONST::LEM*1.2;
  param.Ndiv_Lstep=5;
  param.Lfinal=2.0*CONST::LEM;
  param.Lstep=0.1*CONST::LEM;
  param.flag_run_mode=1;
  param.flag_iter_print=0;
  param.toll=1E-3;
  param.xi_toll=1E-5;

  //XXXXXX

  //Itterate depending on the run mode
  int Ndiv_Lstep=0;
  std::ifstream file_temp2;
  std::string fname_temp=param.output_dir+param.run_name+"_final";
  double Llast_success=0.0;
  double Lstep=param.Lstep;
  int count_run_mode=0;
  parameters param_temp;
  switch(param.flag_run_mode)
    {
    case 0: //Find a single equilibrium structure
      {
	std::cout << "Finding single equilibrium structure" << std::endl;
	//Itterate to find the equilibrium structure
	itterate(p,param);

	break;
      }
    case 1: //Run an array of AM (including finding the CoRoL)
      {
	std::cout << "Finding an increasing AM array of structures" << std::endl;
	
	//Loop until you either reach the final AM or run out of AM subdivistions
	while ((((signbit(Lstep)==0)&&(((p.Ltot-param.Lfinal)/(1+param.Lfinal))<-1E-13))||((signbit(Lstep)==1)&&(((param.Lfinal-p.Ltot)/(1+param.Lfinal))<-1E-13)))&&(Ndiv_Lstep<=param.Ndiv_Lstep)){
	  
	  count_run_mode+=1;
	  std::cout << count_run_mode <<  "\t" << p.Ltot_tar/CONST::LEM << "\t" << p.Ltot/CONST::LEM << "\t" << Ndiv_Lstep << std::endl;

	  //Use try catch to allow for errors
	  try {
	    //Itterate to find the equilibrium structure
	    itterate(p,param);

	    //Check for common issues
	    if (((std::abs((p.Mtot-p.Mtot_tar)/p.Mtot_tar))>1E-13)
		||((std::abs(p.Ltot-p.Ltot_tar)/(p.Ltot_tar+1))>1E-13)) {
	      std::cout << std::abs((p.Mtot-p.Mtot_tar)/p.Mtot_tar) << "\t" << std::abs(p.Ltot-p.Ltot_tar)/(p.Ltot_tar+1) << std::endl; 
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
		     name << param.run_name_base << "_L" << p.Ltot_tar/CONST::LEM;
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
	      write_binary_structure(p, param, "final");

	      //And record where that is
	      fname_temp=param.output_dir+param.run_name+"_final";

	      //And step up the AM
	      Llast_success=p.Ltot_tar;
	      p.Ltot_tar=p.Ltot_tar+Lstep;

	      
	    }

	  }
	  
	  catch (int flag_catch){
	    std::cout << "\t Run failed. Reduce AM step and try again? \t" << flag_catch << "\t" << p.Ltot_tar/CONST::LEM  << std::endl;
	    
	    //Read in the previous successful run to start from
	    file_temp2.open(fname_temp, std::ios::in | std::ios::binary);
	    if (!file_temp2){
	      // Print an error and exit
	      std::cerr << "Input file " << fname_temp << " unreadable" << std::endl;
	      std::exit(1);
	    }
	    param_temp.read_binary(file_temp2);
	    p.read_binary(file_temp2);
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
	    Ndiv_Lstep+=1;
	    Lstep=Lstep/2.0;
	    p.Ltot_tar=Llast_success+Lstep;

	  }
	  
	}

	break;
      }
    }

  
  std::cout<< "HERCULES run complete" << std::endl;

  std::cout << "run time (s) " << (std::clock() - start) / (double)(CLOCKS_PER_SEC)  << std::endl; 



  return 0;
}
