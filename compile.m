aus=version;
kk=strfind(aus,'(');
versioneMatlab = aus(kk+2:kk+6);

if strcmp(versioneMatlab(1:4),'2020')
   mcc -m Array_Dipoles.m -a dipoles_sub.m util.m monte_carlo.m read_labels.m toml.m -o Array_Dipoles_2020
   mcc -m Array_Dipoles_Shim.m -a dipoles_sub.m util.m monte_carlo.m read_labels.m woa.m toml.m ideal_dipole_effect_interface.mexw64 -o Array_Dipoles_Shim_2020
   mcc -m Check_Array_Dipoles.m -a dipoles_sub.m util.m monte_carlo.m read_labels.m toml.m -o Check_Array_Dipoles_2020
   mcc -m Write_Dipoles.m -a dipoles_sub.m util.m toml.m -o Write_Dipoles_2020
   mcc -m Check_Shim_configuration.m -a dipoles_sub.m util.m monte_carlo.m read_labels.m toml.m -o Check_Shim_configuration_2020
else
   mcc -m Array_Dipoles.m -a dipoles_sub.m util.m monte_carlo.m read_labels.m toml.m -o Array_Dipoles
   mcc -m Array_Dipoles_Shim.m -a dipoles_sub.m util.m monte_carlo.m read_labels.m woa.m toml.m ideal_dipole_effect_interface.mexw64 -o Array_Dipoles_Shim
   mcc -m Check_Array_Dipoles.m -a dipoles_sub.m util.m monte_carlo.m read_labels.m toml.m -o Check_Array_Dipoles
   mcc -m Write_Dipoles.m -a dipoles_sub.m util.m toml.m -o Write_Dipoles
   mcc -m Check_Shim_configuration.m -a dipoles_sub.m util.m monte_carlo.m read_labels.m toml.m -o Check_Shim_configuration
end