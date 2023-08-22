.. Overview of rho-p profile EOS

.. _HUG-sec-EOS_files:
   

Fixed :math:`\rho`-:math:`p` relationship
=========================================================================================================

If ``Planet:material_flag_EOS[i]`` is 0, the density of material :math:`i` can be determined based on a fixed, one-to-one :math:`\rho`-:math:`p` relationship. Any monotonically increasing density profile is allowable, but, note that, the :math:`p`-:math:`\rho` relationships are defined at runtime so properties like total energy are not conserved. The function ``EOS::calc_var`` interpolates the given :math:`p`-:math:`\rho` points to calculate the density from a give pressure. The desired :math:`\rho`-:math:`p` relationship must be provided as an ASCII files with columns of pressure, density, temperature and entropy (although the latter two are not used in calculations), wth the location given in ``Planet:EOS_files_std[i]``. The top section of the ASCII file is a header which can be of arbitrary length until the first ``#`` character.
The number given after this character dictates the subtype of the EOS and therefore how the rest of the file is read. 

   0: This is the standard linear interpolation table option. The main part of the EOS file must contain a line of column headers and then four columns in the order: density; pressure; temperature; entropy. All units must be in base SI. When calculating thermodynamic properties the EOS is interpolated linearly. Temperature and entropy are not presently used in the code but values must be present for accurate reading of the EOS.

   1: This is a mixed log and linear interpolation table option. The main part of the EOS file must contain a line of column headers and then four columns in the order: density; pressure; temperature; entropy. All units must be in base SI. When calculating thermodynamic properties the EOS is interpolated linearly for densities above 3000 kg :math:`\mathrm{m}^{-3}` but log-linearly at lower densities. This routine may give better results for low density material such as vapor. Temperature and entropy are not presently used in the code but values must be present for accurate reading of the EOS.
   
   2: This option deals with EOS of the type used in :cite:t:`Hubbard2013`. The main part of the EOS file must contain a line of column headers and then three columns in the order: density; pressure; temperature. All units are in log of centimeter-grams-seconds (cgs) base units. When calculating thermodynamic properties, the EOS is interpolated linearly. Temperature is not presently used in the code but values must be present for accurate reading of the EOS. 

   

