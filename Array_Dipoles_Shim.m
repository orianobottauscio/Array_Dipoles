function Array_Dipoles_Shim(varargin)
%-------------------------------------------------------------------------
% Optimization of the shimming for an array of permanent magnets (PMs)
%
% Dipole model of PM based on paper by R. Engel-Herbert and T. Hesjedal:
%     R. Engel-Herbert and T. Hesjedal
%     Calculation of the magnetic stray field of a uniaxial magnetic domain
%     J. Appl. Phys., Vol. 97, 2005, 074504
%
% The dipole model also include:
%   - the reaction field due to the other PMs
%   - the nonlinear JH behaviour of PM
%   (B = Mu0*(H+J), with J = f(H))
%
% Author: O. Bottauscio (first version: 2025)
%-------------------------------------------------------------------------
Code_Version='2.4.2';

fprintf('Code: Array_Dipoles_Shim, Version: %s\n',Code_Version);
DirRun=pwd;   %Directory di run
fprintf('Running directory: %s\n',DirRun);

warning('off','all');    %ALL Warning message are suppressed
fprintf('ALL Warnings suppressed\n');

% constants
Mu0=4e-7*pi;

% Input from prompt line
n_input=size(varargin,2);
if n_input >= 1
  input_data = varargin{1};
else
  fprintf('Input file missing\n')
end
if ~contains(input_data,'.toml')
  input_data=append(input_data,'.toml');
end

% Opening input data file
if isfile(input_data) == 0
  fprintf('File: %s does not exist\n',input_data)
  return
end

% Reading toml file
toml_data = toml.read(input_data);

input_file_description = toml_data.title;
input_file_version = toml_data.version;

% Units
[scale] = read_labels.readUnit(toml_data);

% Read shimming geometrica data
SHIMMING_GEO = struct;
[ierr,SHIMMING_GEO] = input_shimming_geo(toml_data,SHIMMING_GEO,scale);
if ierr > 0
    return
end

MAGNETI_GEO = struct;

MAGNETI_STATO = struct;

% Read material data
MATERIALI = struct;
[ierr,MATERIALI] = read_labels.readMATERIAL(toml_data,MATERIALI);
if ierr > 0
    return
end

% Read magnet temperature status
TEMPERATURE = struct;
[ierr,TEMPERATURE] = read_labels.readTEMPERATURE(toml_data,TEMPERATURE);
if ierr > 0
    return
end

% Read measurements in DSV
POINTS = struct;
[ierr,POINTS,typemis] = input_DSVMeas(toml_data,POINTS);
if ierr > 0
    return
end

% Input simulations data
SIMUL_DATA = struct;
[ierr,SIMUL_DATA] = read_labels.readSIMUL(toml_data,SIMUL_DATA);
if ierr > 0
    return
end

if strcmpi(MATERIALI.JHcurve,'NO') && SIMUL_DATA.NL
  fprintf('Nonlinear simulation impossible without JH curves\n')
  return
end

% Read data for optimization
SHIMMING_OPT = struct;
[ierr,SHIMMING_OPT,SHIMMING_GEO,MAGNETI_GEO_PREVIOUS] = input_shimming_opt(toml_data,SHIMMING_OPT,SHIMMING_GEO,POINTS,scale,input_data);
if ierr==1
    return
end

SHIMMING_OPT.Mu0=Mu0;

if strcmpi(typemis,'V')   %Volume data in DSV
  [Bmin,Bmax,Bmean,DEV1_ppm,DEV2_ppm] = util.variability(SHIMMING_OPT.B5);
  fprintf('Volume measurements in DSV - \n');
  fprintf('Bmin,Bmax,Bmean [mT]: %f %f %f\n',Bmin*1000,Bmax*1000,Bmean*1000);
  fprintf('DEV1 [ppm]: %f\n',DEV1_ppm);
  fprintf('DEV2 [ppm]: %f\n',DEV2_ppm);
  if strcmpi(SHIMMING_OPT.DevOpt,'DEV3')
      fprintf('Opt. DEV3 not compatible with volume measurements\n');
      return
  end
elseif strcmpi(typemis,'S')   %Surface data in DSV
  [Bmin,Bmax,B0,DEV3_ppm] = util.variability3(SHIMMING_OPT.B5);
  fprintf('Surface measurements in DSV - \n');
  fprintf('Bmin,Bmax,B0 [mT]: %f %f %f\n',Bmin*1000,Bmax*1000,B0*1000);
  fprintf('DEV3 [ppm]: %f\n',DEV3_ppm);
  if strcmpi(SHIMMING_OPT.DevOpt,'DEV1') || strcmpi(SHIMMING_OPT.DevOpt,'DEV2')
      fprintf('Opt. DEV1/DEV2 not compatible with surface measurements\n');
      return
  end
end

%Parametro usato per ottimizzazione
if strcmpi(SHIMMING_OPT.DevOpt,'DEV1')
  SHIMMING_OPT.original_deviation=DEV1_ppm;
elseif strcmpi(SHIMMING_OPT.DevOpt,'DEV2')
  SHIMMING_OPT.original_deviation=DEV2_ppm;
elseif strcmpi(SHIMMING_OPT.DevOpt,'DEV3')
  SHIMMING_OPT.original_deviation=DEV3_ppm;
elseif strcmpi(SHIMMING_OPT.DevOpt,'dB')
  SHIMMING_OPT.original_deviation=(Bmax-Bmin)*1e6;
end  


% Define the positions on the PMs for the optimization run
[SHIMMING_OPT] = define_PM_positions(SHIMMING_OPT,SHIMMING_GEO);

% One block of PMs with PM rotation (0:360). If the angle is > 360 the PM
% is not present
nvars=SHIMMING_OPT.Ndipoli_tot_shim_max;
PM_presence_save=ones(nvars,1);
if strcmpi(SHIMMING_OPT.PM_AngleVar_type,'D')
    nstep_angle=int32(floor(360/SHIMMING_OPT.PM_AngleVar_step));   %Numero di step dell'angolo
    nstep_angle=nstep_angle*2;  % per tenere in conto angoli > 360 (PM non presente)
    variable_conf=true;
    x_input_Min(1,1:nvars)=1;
    x_input_Max(1,1:nvars)=double(nstep_angle);
    intcon(1,:)=1:1:nvars;
elseif strcmpi(SHIMMING_OPT.PM_AngleVar_type,'C')
    x_input_Min(1,1:nvars)=0;
    x_input_Max(1,1:nvars)=720;  % per tenere in conto angoli > 360 (PM non presente)
    variable_conf=true;
    intcon=[];
end
% Tipo di funzione obiettivo
if SIMUL_DATA.reaction || SIMUL_DATA.NL
   fprintf('Optimization with non-ideal magnets with reaction or NL\n');
   Jresidua_magneti=0;   %Non usato
   Opt_parallel=true;  %utilizza ottimizzazione parallela
else
   if SIMUL_DATA.dipole_ideal
     fprintf('Optimization with ideal magnets\n');
     ideal_dipole=1;
   else
     fprintf('Optimization with non-ideal magnets\n');
     ideal_dipole=0;
   end
   Temperature_magneti=TEMPERATURE.Tactual;
   nmat=SHIMMING_OPT.PM_material;
   Jresidua_ref=MATERIALI.JrNL(nmat,1);
   Tref=MATERIALI.Tref(nmat,1);
   JvT=MATERIALI.JvT(nmat,1);
   Jresidua_magneti = util.Jr_versus_T(JvT,Temperature_magneti,Tref,Jresidua_ref);  
   Opt_parallel=true;  %utilizza ottimizzazione parallela
end

Mex_FORTRAN=true;   %Per attivare o meno Mex Fortran in routine della function handle
%---------------------------------------------------------------
%  Section of Genetic Algorithm optimization
%---------------------------------------------------------------

% Definizione function handle per Global Optimization
x_input=zeros(1,nvars);  %solo per inizializzazione per function haldle
f = define_handle_function(x_input,MAGNETI_GEO,TEMPERATURE,MAGNETI_STATO,MATERIALI,SIMUL_DATA,...
                           SHIMMING_OPT,SHIMMING_GEO,POINTS,ideal_dipole,Jresidua_magneti,...
                           PM_presence_save,variable_conf,Mex_FORTRAN);

k = strfind(SHIMMING_OPT.Global_Algorithm,'GA');
if ~isempty(k)
    aus=SHIMMING_OPT.Global_Algorithm;
    SHIMMING_OPT.Global_Algorithm=aus(1:2);
    nGARun=str2num(aus(3:end));
end

% Eventuale definizione vincolo sul numero di magneti max da aggiungere (solo per GA)
SHIMMING_OPT.flag_limitPM=false;   %Default senza limiti sui PM
if strcmpi(SHIMMING_OPT.Global_Algorithm,'GA')
  if SHIMMING_OPT.MaxPM_added > 0
    if SHIMMING_OPT.MaxPM_added < nvars
      SHIMMING_OPT.flag_limitPM=true;   %Attiva controllo su limite massimo magneti aggiunti essendo nvars superiore al limite
    end
  end
end
if SHIMMING_OPT.flag_limitPM
  fprintf('Limit on added PMs active - Limit value: %d\n',SHIMMING_OPT.MaxPM_added);
end
fc = @(x_input) myconstraint(x_input,SHIMMING_OPT,PM_presence_save,variable_conf);

Tolerance=SHIMMING_OPT.Tolerance;
computational_time_GA=0;
evaluation_optGA=[];
OutputGA=[];

if strcmpi(SHIMMING_OPT.Global_Algorithm,'GA')
  start_optimization = tic;
  fprintf('----OPTIMIZATION with GA_clever----\n');
  fprintf('N. of parameters: %d\n',nvars);
  PopulationSize=100;
  MaxGenerations=1000;
  MaxStallGenerations=100;    %old 100
  CrossoverFraction=0.5;   %old 0.9
  EliteCount=2;
  options = optimoptions('ga', ...
      'PopulationSize', PopulationSize, ...
      'MaxGenerations', MaxGenerations, ...
      'MaxStallGenerations', MaxStallGenerations, ... % Si ferma appena il grafico si appiattisce
      'CrossoverFraction', CrossoverFraction, ...   % 50% mutazione, 50% crossover
      'EliteCount', EliteCount, ...            % Minima conservazione per evitare cloni
      'UseParallel', Opt_parallel, ...    %Opt_parallel
      'UseVectorized', false, ...
      'PlotFcn', {@gaplotdistance,@gaplotbestf});    %@gaplotscores

  % Ciclo di nGARun riavvii intelligenti
  bestX = [];
  bestFval = inf;
  rnd_i1=int32(round(double(nvars)/8));
  rnd_i2=int32(round(double(nvars)/3));
  tic
  for run = 1:nGARun
      if run > 1
          % Crea 300 varianti della miglior soluzione cambiando da 3 a 8 variabili a caso
          nPerturbed = PopulationSize / 2;
          perturbedPop = repmat(bestX, nPerturbed, 1);
          for i = 1:nPerturbed
              idx = randperm(nvars, randi([rnd_i1, rnd_i2])); % Cambia da 1/8 a 1/3 di variabili
              perturbedPop(i, idx) = randi([x_input_Min(1), x_input_Max(1)], 1, length(idx)); % Adatta se lb/ub variano per colonna
          end
          % L'altra metà della popolazione è totalmente casuale
          randomPop = round(x_input_Min + lhsdesign(PopulationSize - nPerturbed, nvars) .* (x_input_Max - x_input_Min));
          options.InitialPopulationMatrix = [bestX; perturbedPop(1:end-1, :); randomPop];
      end
      [x,fval,exitflagGA,OutputGA] = ga(f,nvars,[],[],[],[],x_input_Min,x_input_Max,fc,intcon,options);
      if fval < bestFval
          bestFval = fval;
          bestX = x;
      end
      fprintf('Run %d completato - Miglior fval: %f\n', run, bestFval);
  end

  toc

  evaluation_optGA=bestFval;
  x_input_good=bestX;    %Save the output of GA
  computational_time_GA=toc(start_optimization);
  evaluation_opt=evaluation_optGA;
  fprintf('Number of generations: %d\n', OutputGA.generations);
  fprintf('Computational time: %.1f\n',computational_time_GA);
  fprintf('Optimal value of Deviation after GA: %.1f\n',evaluation_optGA);

elseif strcmpi(SHIMMING_OPT.Global_Algorithm,'SU')
  start_optimization = tic;
  fprintf('----OPTIMIZATION with SU----\n');
  fprintf('N. of parameters: %d\n',nvars);

  options = optimoptions('surrogateopt',...
                         'MaxFunctionEvaluations', 2000, ...
                         'UseParallel', Opt_parallel, ...
                         'PlotFcn', 'surrogateoptplot');
  [x_input,evaluation_optGA,exitflagGA,OutputGA] = surrogateopt(f,x_input_Min,x_input_Max,intcon,options);
  x_input_good=x_input;    %Save the output of SU
  computational_time_GA=toc(start_optimization);
  evaluation_opt=evaluation_optGA;
  fprintf('Computational time: %.1f\n',computational_time_GA);
  fprintf('Optimal value of Deviation after GA: %.1f\n',evaluation_optGA);

end

if strcmpi(SHIMMING_OPT.PM_AngleVar_type,'D')
% Adatta la soluzione ottimale del GA in valore di angolo continuo    
    x_input_good=(x_input_good-1)*SHIMMING_OPT.PM_AngleVar_step;
    SHIMMING_OPT.PM_AngleVar_type='C';    %Algoritmi LA richiedono variazione continua
end
%---------------------------------------------------------------
% Se FreezePM = true, congela le posizioni dei PMs che portano
% a valore ottimale della Global Optimization (PM_presence_save)
% Riduce il numero di variabili in input (No. PMs fissato)
%---------------------------------------------------------------
if SHIMMING_OPT.FreezePM
  [~,PM_presence_save] = from_input_to_PM(x_input_good,SHIMMING_OPT,PM_presence_save,variable_conf);
  variable_conf=false;   %Dopo aver congelato i PM presenti, modifica il flag
  if sum(PM_presence_save)>0
    x_input_good_rid=x_input_good(PM_presence_save>0);
    nvars_rid=sum(PM_presence_save);
    fprintf('No. Added magnets after Global Optimization (kept fixed): %d\n',nvars_rid);
  else
    x_input_good_rid=x_input_good;
    nvars_rid=nvars;
    fprintf('No added magnets after Global Optimization\n');
  end
else
  x_input_good_rid=x_input_good;
  nvars_rid=nvars;
end

%---------------------------------------------------------------
%  Section of Local Algorithm optimization
%---------------------------------------------------------------

% Ridefinisco la funziona handle per aggiornare i parametri
f = define_handle_function(x_input_good_rid,MAGNETI_GEO,TEMPERATURE,MAGNETI_STATO,MATERIALI,SIMUL_DATA,...
                           SHIMMING_OPT,SHIMMING_GEO,POINTS,ideal_dipole,Jresidua_magneti,...
                           PM_presence_save,variable_conf,Mex_FORTRAN);

SHIMMING_OPT.LA=false;
computational_time_LA=0;
Var_input=SHIMMING_OPT.Local_Var_input;  %Variazioni angolo per Local Optimization

if ~strcmpi(SHIMMING_OPT.Local_Algorithm,'NO')
  start_optimization = tic;
  fprintf('N. of parameters: %d\n',nvars_rid);
  x_input_start = x_input_good_rid;
  SHIMMING_OPT.LA=true;
end

if strcmpi(SHIMMING_OPT.Local_Algorithm,'SA')
  fprintf('----OPTIMIZATION with Simulated Annealing----\n');
  options = optimoptions('simulannealbnd','FunctionTolerance',Tolerance);
  [x_input_rid,~,~,~] = simulannealbnd(f,x_input_start,x_input_start-Var_input,x_input_start+Var_input,options);
  evaluation_optLA = f(x_input_rid);   %Effettua una rivalutazione della funzione obiettivo per casi nonlinear
  if evaluation_optLA > evaluation_opt   %Se al termine di SA risultato peggiore, ripristina risultato GA
    fprintf('WARNING: SA provides worst result: recovered GA solution\n');
  else
    evaluation_opt=evaluation_optLA;
    x_input_good_rid = x_input_rid;
  end
elseif strcmpi(SHIMMING_OPT.Local_Algorithm,'PS')
  fprintf('----OPTIMIZATION with Patternsearch----\n');
  options = optimoptions('patternsearch','FunctionTolerance',Tolerance,'StepTolerance',Tolerance);
%  options = optimoptions('patternsearch','FunctionTolerance',Tolerance,'StepTolerance',Tolerance,Algorithm="nups");
  [x_input_rid,~,~,~] = patternsearch(f,x_input_start,[],[],[],[],...
                                    x_input_start-Var_input,x_input_start+Var_input,[],options);
  evaluation_optLA = f(x_input_rid);   %Effettua una rivalutazione della funzione obiettivo per casi nonlinear
  if evaluation_optLA > evaluation_opt   %Se al termine di Patternsearch risultato peggiore, ripristina risultato GA
    fprintf('WARNING: Patternsearch provides worst result: recovered GA solution\n');
  else
    evaluation_opt=evaluation_optLA;
    x_input_good_rid = x_input_rid;
  end
elseif strcmpi(SHIMMING_OPT.Local_Algorithm,'FM')
  fprintf('----OPTIMIZATION with Fmincon----\n');
  if nvars_rid > 500
    options = optimoptions('fmincon','ObjectiveLimit',Tolerance,'Algorithm','interior-point','MaxFunctionEvaluations',5000);
  else
%    options = optimoptions('fmincon','ObjectiveLimit',Tolerance,'Algorithm','active-set','MaxFunctionEvaluations',5000);
    options = optimoptions('fmincon','ObjectiveLimit',Tolerance,'Algorithm','sqp','MaxFunctionEvaluations',5000);
  end
  [x_input_rid,~,~,~] = fmincon(f,x_input_start,[],[],[],[],...
      x_input_start-Var_input,x_input_start+Var_input,[],options);
  evaluation_optLA = f(x_input_rid);   %Effettua una rivalutazione della funzione obiettivo per casi nonlinear
  if evaluation_optLA > evaluation_opt   %Se al termine di Fmincon risultato peggiore, ripristina il precedente
    fprintf('WARNING: Fmincon provides worst result: recovered best solution\n');
  else
    evaluation_opt=evaluation_optLA;
    x_input_good_rid = x_input_rid;
  end
elseif strcmpi(SHIMMING_OPT.Local_Algorithm,'LSQ+MC')
  Max_iter=200;
  Max_iter_noChange=5;
  Max_fval=700;
  N_estrazioni=SHIMMING_OPT.MC_extraction;
  fprintf('----OPTIMIZATION with LSQ+MC----\n');
  options = optimoptions('lsqnonlin',...
              'Algorithm','trust-region-reflective',...
              'FunctionTolerance',Tolerance,...
              'UseParallel', Opt_parallel, ...
              'MaxFunctionEvaluations',Max_fval,...
              'display','off',...
              'FinDiffRelStep',1e-4);
  iter_noChange=0;
  iter=0;
  while iter_noChange<=Max_iter_noChange && iter <= Max_iter
    iter=iter+1;
    [x_input_rid,~,~,~] = lsqnonlin(f,x_input_start,x_input_start-Var_input,x_input_start+Var_input,...
                               [],[],[],[],[],options);
%    [x_output,evaluation_optLA] = monte_carlo.MC_opt(f,x_input_rid,N_estrazioni,Var_input,nvars_rid);
    [x_output,evaluation_optLA] = monte_carlo.MC_opt_par(f,x_input_rid,N_estrazioni,Var_input,nvars_rid);
    if evaluation_optLA < evaluation_opt
      evaluation_opt = evaluation_optLA;
      x_input_good_rid=x_output;
      iter_noChange=0;
    else
      iter_noChange=iter_noChange+1;
    end
    x_input_start = x_output;
    fprintf('Iter No. %d - Deviation value: %.1f\n',iter,evaluation_opt);
  end
end

if ~strcmpi(SHIMMING_OPT.Local_Algorithm,'NO')
  computational_time_LA=toc(start_optimization);
  fprintf('Computational time: %.1f\n',computational_time_LA);
  fprintf('Optimal value of Deviation after LA: %.1f\n',evaluation_optLA);
end
%=======================================================================
computational_time=computational_time_GA+computational_time_LA;
fprintf('Total computational time: %.1f\n',computational_time);
%
%=======================================================================
[dir_mag_shim,PM_presence] = from_input_to_PM(x_input_good_rid,SHIMMING_OPT,PM_presence_save,variable_conf);

% Reconstruct position of PM added in shimming and adjust final field in DSV
[SHIMMING_OPT,MAGNETI_GEO,SHIMMING_GEO] = configuration_at_end(PM_presence,dir_mag_shim,...
                                          MAGNETI_GEO,TEMPERATURE,MAGNETI_STATO,...
                                          MATERIALI,SIMUL_DATA,SHIMMING_OPT,SHIMMING_GEO,POINTS);
fprintf('#################### SUMMARY ##########################\n');
if MAGNETI_GEO.Ndipoli_tot == 0
  fprintf('NO MAGNETS ADDED AT THIS RUN\n');
  fprintf('Original value deviation is kept\n');
  return
end

if strcmpi(SHIMMING_OPT.DevOpt,'DEV1')
  fprintf('Original value of DEV1 before shimming (ppm): %.2f\n',SHIMMING_OPT.original_deviation);
  [Bmin,Bmax,Bmean,DEV1_ppm,DEV2_ppm] = util.variability(SHIMMING_OPT.B5);
  fprintf('Bmin,Bmax,Bmean [mT]: %.2f %.2f %.2f\n',Bmin*1000,Bmax*1000,Bmean*1000);
  fprintf('dB [uT]: %.3f\n',(Bmax-Bmin)*1e6);
  fprintf('DEV1 [ppm]: %.1f\n',DEV1_ppm);
  fprintf('DEV2 [ppm]: %.1f\n',DEV2_ppm);
elseif strcmpi(SHIMMING_OPT.DevOpt,'DEV2')
  fprintf('Original value of DEV2 before shimming (ppm): %.2f\n',SHIMMING_OPT.original_deviation);
  [Bmin,Bmax,Bmean,DEV1_ppm,DEV2_ppm] = util.variability(SHIMMING_OPT.B5);
  fprintf('Bmin,Bmax,Bmean [mT]: %.2f %.2f %.2f\n',Bmin*1000,Bmax*1000,Bmean*1000);
  fprintf('dB [uT]: %.3f\n',(Bmax-Bmin)*1e6);
  fprintf('DEV1 [ppm]: %.1f\n',DEV1_ppm);
  fprintf('DEV2 [ppm]: %.1f\n',DEV2_ppm);
elseif strcmpi(SHIMMING_OPT.DevOpt,'DEV3')
  fprintf('Original value of DEV3 before shimming (ppm): %.2f\n',SHIMMING_OPT.original_deviation);
  [Bmin,Bmax,B0,DEV3_ppm] = util.variability3(SHIMMING_OPT.B5);
  fprintf('Bmin,Bmax,B0 [mT]: %.2f %.2f %.2f\n',Bmin*1000,Bmax*1000,B0*1000);
  fprintf('dB [uT]: %.3f\n',(Bmax-Bmin)*1e6);
  fprintf('DEV3 [ppm]: %.1f\n',DEV3_ppm);
elseif strcmpi(SHIMMING_OPT.DevOpt,'dB')
  fprintf('Original value of dB before shimming (uT): %.2f\n',SHIMMING_OPT.original_deviation);
  if strcmpi(typemis,'V')   %Volume data in DSV
    [Bmin,Bmax,Bmean,DEV1_ppm,DEV2_ppm] = util.variability(SHIMMING_OPT.B5);
    fprintf('Bmin,Bmax,Bmean [mT]: %.2f %.2f %.2f\n',Bmin*1000,Bmax*1000,Bmean*1000);
    fprintf('dB [uT]: %.3f\n',(Bmax-Bmin)*1e6);
    fprintf('DEV1 [ppm]: %.1f\n',DEV1_ppm);
    fprintf('DEV2 [ppm]: %.1f\n',DEV2_ppm);
  elseif strcmpi(typemis,'S')   %Surface data in DSV
    [Bmin,Bmax,B0,DEV3_ppm] = util.variability3(SHIMMING_OPT.B5);
    fprintf('Bmin,Bmax,B0 [mT]: %.2f %.2f %.2f\n',Bmin*1000,Bmax*1000,B0*1000);
    fprintf('dB [uT]: %.3f\n',(Bmax-Bmin)*1e6);
    fprintf('DEV3 [ppm]: %.1f\n',DEV3_ppm);
  end
end

if SHIMMING_OPT.Run == 1
% Check if directory exists
    if isfolder(SHIMMING_OPT.ShimmingDir) == true
       FileTypesToErase = {'.txt','.mat'};
       EraseFileContents(SHIMMING_OPT.ShimmingDir, FileTypesToErase);
    else
      mkdir(SHIMMING_OPT.ShimmingDir);
    end
end
filemat=append(SHIMMING_OPT.ShimmingDir,'\',SHIMMING_OPT.ending_state);
if MAGNETI_GEO_PREVIOUS.exist
   MAGNETI_GEO = assemblea_magneti(MAGNETI_GEO_PREVIOUS,MAGNETI_GEO);
   Delta_magnets=MAGNETI_GEO.Ndipoli_tot-MAGNETI_GEO_PREVIOUS.Ndipoli_tot;
else
   Delta_magnets=MAGNETI_GEO.Ndipoli_tot;
end
fprintf('Added magnets: %d\n',Delta_magnets);

% Raccoglie posizioni nuovi PMs
newPM_position = position_PM_added(SHIMMING_OPT,SHIMMING_GEO,Delta_magnets);

MatrixShimming=SHIMMING_GEO.MatrixShimming;
FieldValues=SHIMMING_OPT.B5;
Run=SHIMMING_OPT.Run;
Deviation_after_optimization=evaluation_opt;
save(filemat,'MAGNETI_GEO','MatrixShimming','FieldValues','Run','Delta_magnets','Deviation_after_optimization');
save(filemat,'Code_Version','input_file_description','input_file_version','-append');
save(filemat,'computational_time','-append');
save(filemat,'OutputGA','evaluation_optGA','-append');


% Extract general info for optimization to be saved
if SHIMMING_GEO.sector_type == 1
  INFO_SHIM_GEO = rmfield (SHIMMING_GEO,{'MatrixShimming','Xslot','Yslot'});
elseif SHIMMING_GEO.sector_type == 2
  INFO_SHIM_GEO = rmfield (SHIMMING_GEO,{'MatrixShimming','angoloslot'});
end

INFO_SHIM_OPT = rmfield (SHIMMING_OPT,{'B5'});
save(filemat,'INFO_SHIM_GEO','INFO_SHIM_OPT','-append');
save(filemat,'newPM_position','-append');
save(filemat,'SIMUL_DATA','TEMPERATURE','-append');
%
if strcmpi(SHIMMING_OPT.DevOpt,'DEV1') || strcmpi(SHIMMING_OPT.DevOpt,'DEV2')
  Bmean_mT=Bmean*1000;
  save(filemat,'DEV1_ppm','DEV2_ppm','Bmean_mT','-append');
elseif strcmpi(SHIMMING_OPT.DevOpt,'DEV3')
  B0_mT=B0*1000;
  save(filemat,'DEV3_ppm','B0_mT','-append');
elseif strcmpi(SHIMMING_OPT.DevOpt,'dB')
  if strcmpi(typemis,'V')
    Bmean_mT=Bmean*1000;
    save(filemat,'DEV1_ppm','DEV2_ppm','Bmean_mT','-append');
  elseif strcmpi(typemis,'S')
    B0_mT=B0*1000;
    save(filemat,'DEV3_ppm','B0_mT','-append');
  end
end
save(filemat,'MATERIALI','POINTS','-append');   %Servono per poter usare il programma Check_Shim_configuration

fprintf('Results of shimming saved in file: %s\n',filemat);
fprintf('#######################################################\n');

if evaluation_opt > SHIMMING_OPT.original_deviation
  fprintf('WARNING: the starting value of Deviation before this optimization step was better\n');
  fprintf('DELETE this run\n');
  fprintf('Original value of Deviation before shimming: %.2f\n',SHIMMING_OPT.original_deviation);
  fprintf('Deviation after this step: %.1f\n',evaluation_opt);
end

end



function [c, ceq] = myconstraint(x_input,SHIMMING_OPT,PM_presence_save,variable_conf)
npar=size(x_input,1);
Nmax=length(PM_presence_save);
ceq=[];
if  ~SHIMMING_OPT.flag_limitPM
  c=[];
  return
end
PM_presence=PM_presence_save;
dir_mag_shim=zeros(1,Nmax);
c=zeros(npar,1);
for np=1:npar
  if strcmpi(SHIMMING_OPT.PM_AngleVar_type,'C')
    dir_mag_shim(PM_presence>0)=x_input(np,1);
  elseif strcmpi(SHIMMING_OPT.PM_AngleVar_type,'D')
    dir_mag_shim(PM_presence>0)=(x_input(np,1)-1)*SHIMMING_OPT.PM_AngleVar_step;
  end
  dir_mag_shim=transpose(dir_mag_shim);
  if variable_conf
      PM_presence(dir_mag_shim>=360)=0;
  end
  nPM=sum(PM_presence);  %Numero di PM che verrebbero aggiunti
  c(np,1) = nPM - SHIMMING_OPT.MaxPM_added;   % Vincolo che deve essere <= 0
end
return
end


function EraseFileContents(FullDirectory, FileTypesToErase)
%ERASEFILECONTENTS Erases files of specified types in directory
for i = 1:length(FileTypesToErase)
    ThisFileType = FileTypesToErase{i};
    ThisFileTypePattern = strcat('*',ThisFileType);
    FullFilePattern = fullfile(FullDirectory, ThisFileTypePattern); 
    TheFiles = dir(FullFilePattern);
    for j = 1:length(TheFiles)
      BaseFileName = TheFiles(j).name;
      FullFileName = fullfile(FullDirectory, BaseFileName);
      delete(FullFileName);
    end
end
return
end


function newPM_position = position_PM_added(SHIMMING_OPT,SHIMMING_GEO,Delta_magnets)
newPM_position=zeros(Delta_magnets,3);
ii=0;
for Nr=1:SHIMMING_GEO.Nring_tot
    for Ns=1:SHIMMING_GEO.Nsector_available
        for Nm=1:SHIMMING_GEO.Nslot_per_sector
           if SHIMMING_GEO.MatrixShimming(Nr,Ns,Nm) == SHIMMING_OPT.Run
             ii=ii+1;
             newPM_position(ii,1)=Nr;
             newPM_position(ii,2)=Ns;
             newPM_position(ii,3)=Nm;
           end
        end
    end
end
if ii ~= Delta_magnets
    frpintf('Error in MatrixShimming matrix\n)');
end

aus=erase(SHIMMING_OPT.ending_state,'.mat');
filePM=append(SHIMMING_OPT.ShimmingDir,'\',aus,'_addPMs.txt');
fid = fopen(filePM,'w');
for ii=1:Delta_magnets
  fprintf(fid,'PM No. %d - Ring No. %d, Sector No. %d, Slot No. %d\n',ii,...
      newPM_position(ii,1),newPM_position(ii,2),newPM_position(ii,3));
end
fclose(fid);
return
end


function [dir_mag_shim,PM_presence] = from_input_to_PM(x_input,SHIMMING_OPT,PM_presence_save,variable_conf)
PM_presence=PM_presence_save;
dir_mag_shim=nan(SHIMMING_OPT.Ndipoli_tot_shim_max,1);
if strcmpi(SHIMMING_OPT.PM_AngleVar_type,'C')
  dir_mag_shim(PM_presence>0)=x_input;
elseif strcmpi(SHIMMING_OPT.PM_AngleVar_type,'D')
  dir_mag_shim(PM_presence>0)=(x_input-1)*SHIMMING_OPT.PM_AngleVar_step;
end
if variable_conf
  PM_presence(dir_mag_shim>=360)=0;
end
return
end


function MAGNETI_GEO = assemblea_magneti(MAGNETI_GEO_PREVIOUS,MAGNETI_GEO)
nold = MAGNETI_GEO_PREVIOUS.Ndipoli_tot;
new = MAGNETI_GEO.Ndipoli_tot;
MAGNETI_GEO_PREVIOUS.xdip(nold+1:nold+new,1)=MAGNETI_GEO.xdip(1:new,1);
MAGNETI_GEO_PREVIOUS.ydip(nold+1:nold+new,1)=MAGNETI_GEO.ydip(1:new,1);
MAGNETI_GEO_PREVIOUS.zdip(nold+1:nold+new,1)=MAGNETI_GEO.zdip(1:new,1);
MAGNETI_GEO_PREVIOUS.angle(nold+1:nold+new,1)=MAGNETI_GEO.angle(1:new,1);
MAGNETI_GEO_PREVIOUS.cubo_dimU2(nold+1:nold+new,1)=MAGNETI_GEO.cubo_dimU2(1:new,1);
MAGNETI_GEO_PREVIOUS.cubo_dimV2(nold+1:nold+new,1)=MAGNETI_GEO.cubo_dimV2(1:new,1);
MAGNETI_GEO_PREVIOUS.cubo_dimW2(nold+1:nold+new,1)=MAGNETI_GEO.cubo_dimW2(1:new,1);
MAGNETI_GEO_PREVIOUS.mat_number(nold+1:nold+new,1)=MAGNETI_GEO.mat_number(1:new,1);

MAGNETI_GEO=MAGNETI_GEO_PREVIOUS;
MAGNETI_GEO.Ndipoli_tot=nold+new;
MAGNETI_GEO=rmfield(MAGNETI_GEO,'exist');
return
end


function [SHIMMING_OPT,MAGNETI_GEO,SHIMMING_GEO] = configuration_at_end(PM_presence,dir_mag_shim,...
                                                   MAGNETI_GEO,TEMPERATURE,MAGNETI_STATO,...
                                                   MATERIALI,SIMUL_DATA,SHIMMING_OPT,SHIMMING_GEO,POINTS)
[MAGNETI_GEO,SHIMMING_GEO] = build_dipole_shim_end(PM_presence,dir_mag_shim,MAGNETI_GEO,SHIMMING_OPT,SHIMMING_GEO);
if MAGNETI_GEO.Ndipoli_tot == 0
  return
end
%
MAGNETI_STATO.Temperature_magneti=ones(MAGNETI_GEO.Ndipoli_tot,1)*TEMPERATURE.Tactual;
for n=1:MATERIALI.Nlist
  mat_number=MATERIALI.Lista(n,1);
  Jresidua_relativo(mat_number,1)=1.0;   %For the DET simulations the JH curves are not rescaled
end
[MAGNETI_STATO] = dipoles_sub.assegna_valori_dipoles(MAGNETI_GEO,MATERIALI,MAGNETI_STATO,Jresidua_relativo);
recompute=true;
first=true;
% Initialization
L=0;
U=0;
P=0;
Tnoto2=0;
output_JHmag=true;
[~,~,~,~,BFIELD,MAGNETI_STATO] = dipoles_sub.output_dipoles(first,SIMUL_DATA.reaction,SIMUL_DATA.NL,...
    recompute,MAGNETI_GEO,MAGNETI_STATO,MATERIALI,POINTS,L,U,P,Tnoto2,SHIMMING_OPT.Mu0,output_JHmag);
B5 = util.estrai_output(SIMUL_DATA,BFIELD);
SHIMMING_OPT.B5=SHIMMING_OPT.B5+B5;
return
end


function [ierr,POINTS,typemis] = input_DSVMeas(toml_data,POINTS)
ierr=0;
if ~isfield(toml_data.shimming,'measurement')
    fprintf('Field [shimming.pm.measurement] not present\n');
    ierr=1;
    return
end
if ~isfield(toml_data.shimming.measurement,'filemis')
    fprintf('Field [shimming.pm.measurement.filemis] not present\n');
    ierr=1;
    return
end
if ~isfield(toml_data.shimming.measurement,'component')
    fprintf('Field [shimming.pm.measurement.component] not present\n');
    ierr=1;
    return
end
if ~isfield(toml_data.shimming.measurement,'typemis')
    fprintf('Field [shimming.pm.measurement.typemis] not present\n');
    ierr=1;
    return
end
typemis=toml_data.shimming.measurement.typemis;
nomemis=toml_data.shimming.measurement.filemis;
aus=load(nomemis);
POINTS.Npoint=size(aus.acqPos,1);
POINTS.xp=aus.acqPos(:,1)*1e-3;
POINTS.yp=aus.acqPos(:,2)*1e-3;
POINTS.zp=aus.acqPos(:,3)*1e-3;
if strcmpi(toml_data.shimming.measurement.component,'x')
  POINTS.B5=abs(aus.realField(:,1))/1000.;
elseif strcmpi(toml_data.shimming.measurement.component,'y')
  POINTS.B5=abs(aus.realField(:,2))/1000.;
elseif strcmpi(toml_data.shimming.measurement.component,'z')
  POINTS.B5=abs(aus.realField(:,3))/1000.;
elseif strcmpi(toml_data.shimming.measurement.component,'max')
  POINTS.B5=sqrt(aus.realField(:,1)^2+aus.realField(:,2)^2+aus.realField(:,3)^2)/1000.;
end
return
end


function [ierr,SHIMMING_OPT,SHIMMING_GEO,MAGNETI_GEO_PREVIOUS] = input_shimming_opt(toml_data,SHIMMING_OPT,SHIMMING_GEO,POINTS,scale,input_data)
ierr=0;
if ~isfield(toml_data.shimming,'opt_rules')
    fprintf('Field [shimming.opt_rules] not present\n');
    ierr=1;
    return
end
if ~isfield(toml_data.shimming.opt_rules,'PM_AngleVar_type')
    fprintf('Field [shimming.opt_rules.PM_AngleVar_type] not present\n');
    ierr=1;
    return
end

if strcmpi(toml_data.shimming.opt_rules.PM_AngleVar_type,'D')
  if ~isfield(toml_data.shimming.opt_rules,'PM_AngleVar_step')
      fprintf('Field [shimming.opt_rules.PM_AngleVar_step] not present\n');
      ierr=1;
      return
  end
end

if ~isfield(toml_data.shimming.opt_rules,'PM_size')
    fprintf('Field [shimming.opt_rules.PM_size] not present\n');
    ierr=1;
    return
end
if ~isfield(toml_data.shimming.opt_rules,'PM_material')
    fprintf('Field [shimming.opt_rules.PM_material] not present\n');
    ierr=1;
    return
end

if isfield(toml_data.shimming.opt_rules,'ring_to_be_used')
  SHIMMING_OPT.ring_to_be_used=toml_data.shimming.opt_rules.ring_to_be_used;
  aa=SHIMMING_OPT.ring_to_be_used > SHIMMING_GEO.Nring_tot;
  if any(aa)
    fprintf('Error in data of Field [shimming.opt_rules.ring_to_be_used]\n');
    ierr=1;
    return
  end
else
  SHIMMING_OPT.ring_to_be_used=1:1:SHIMMING_GEO.Nring_tot;
end
SHIMMING_OPT.Nring_used=length(SHIMMING_OPT.ring_to_be_used);

if isfield(toml_data.shimming.opt_rules,'sector_to_be_used')
  SHIMMING_OPT.sector_to_be_used=toml_data.shimming.opt_rules.sector_to_be_used;
  aa=SHIMMING_OPT.sector_to_be_used > SHIMMING_GEO.Nsector_available;
  if any(aa)
    fprintf('Error in data of Field [shimming.opt_rules.sector_to_be_used]\n');
    ierr=1;
    return
  end
else
  SHIMMING_OPT.sector_to_be_used=1:1:SHIMMING_GEO.Nsector_available;
end
SHIMMING_OPT.Nsector_used=length(SHIMMING_OPT.sector_to_be_used);

if isfield(toml_data.shimming.opt_rules,'slot_to_be_used')
  SHIMMING_OPT.slot_to_be_used=toml_data.shimming.opt_rules.slot_to_be_used;
  aa=SHIMMING_OPT.slot_to_be_used > SHIMMING_GEO.Nslot_per_sector;
  if any(aa)
    fprintf('Error in data of Field [shimming.opt_rules.Nslot_per_sector]\n');
    ierr=1;
    return
  end
else
  SHIMMING_OPT.slot_to_be_used=1:1:SHIMMING_GEO.Nslot_per_sector;
end
SHIMMING_OPT.Nslot_used=length(SHIMMING_OPT.slot_to_be_used);

SHIMMING_OPT.PM_AngleVar_type=toml_data.shimming.opt_rules.PM_AngleVar_type;
if strcmpi(SHIMMING_OPT.PM_AngleVar_type,'C')
    SHIMMING_OPT.PM_AngleVar_step=[];
elseif strcmpi(SHIMMING_OPT.PM_AngleVar_type,'D')
    SHIMMING_OPT.PM_AngleVar_step=toml_data.shimming.opt_rules.PM_AngleVar_step;
end
SHIMMING_OPT.cubo_dimU2_shim_ref=toml_data.shimming.opt_rules.PM_size(1)*scale;
SHIMMING_OPT.cubo_dimV2_shim_ref=toml_data.shimming.opt_rules.PM_size(2)*scale;
SHIMMING_OPT.cubo_dimW2_shim_ref=toml_data.shimming.opt_rules.PM_size(3)*scale;
SHIMMING_OPT.PM_material=toml_data.shimming.opt_rules.PM_material;


if isfield(toml_data.shimming.opt_rules,'dev_to_be_optimized')
  SHIMMING_OPT.DevOpt=toml_data.shimming.opt_rules.dev_to_be_optimized;
else
  SHIMMING_OPT.DevOpt='dB';
end

if isfield(toml_data.shimming.opt_rules,'shimming_Dir')
  SHIMMING_OPT.ShimmingDir=toml_data.shimming.opt_rules.shimming_Dir;
else
  SHIMMING_OPT.ShimmingDir=erase(input_data,'.toml');
end

if isfield(toml_data.shimming.opt_rules,'ending_state')
  SHIMMING_OPT.ending_state=toml_data.shimming.opt_rules.ending_state;
else
  SHIMMING_OPT.ending_state='shimming_output';
end

if isfield(toml_data.shimming.opt_rules,'restart')
  SHIMMING_OPT.restart=toml_data.shimming.opt_rules.restart;
else
  SHIMMING_OPT.restart=false;
end

if SHIMMING_OPT.restart
  if ~isfield(toml_data.shimming.opt_rules,'starting_state')
    fprintf('Field [shimming.opt_rules.starting_state] not present\n');
    ierr=1;
    return
  end
  SHIMMING_OPT.starting_state=toml_data.shimming.opt_rules.starting_state;
  filemat=append(SHIMMING_OPT.ShimmingDir,'\',SHIMMING_OPT.starting_state);
  aus=load(filemat);
  SHIMMING_GEO.MatrixShimming=aus.MatrixShimming;
  MAGNETI_GEO_PREVIOUS=aus.MAGNETI_GEO;
  MAGNETI_GEO_PREVIOUS.exist=true;
  SHIMMING_OPT.B5=aus.FieldValues;
  SHIMMING_OPT.Run=aus.Run+1;
  clear aus
else
  MAGNETI_GEO_PREVIOUS.exist=false;
  SHIMMING_OPT.B5=POINTS.B5;
  SHIMMING_OPT.Run=1;
end

if isfield(toml_data.shimming.opt_rules,'Tolerance')
  SHIMMING_OPT.Tolerance=toml_data.shimming.opt_rules.Tolerance;
else
  SHIMMING_OPT.Tolerance=1e-4;
end

% Select among the available Global Algorithms: GA, SW, WO
if isfield(toml_data.shimming.opt_rules,'Global_Algorithm')
  SHIMMING_OPT.Global_Algorithm=toml_data.shimming.opt_rules.Global_Algorithm;
else
  SHIMMING_OPT.Global_Algorithm='GA';   %Default: GA
end

% Select among the available Local Algorithms: Patternsearch,Fmincon,SA,LSQ+MC 
if isfield(toml_data.shimming.opt_rules,'Local_Algorithm')
  SHIMMING_OPT.Local_Algorithm=toml_data.shimming.opt_rules.Local_Algorithm;
else
  SHIMMING_OPT.Local_Algorithm='LSQ+MC';  %Default: LSQ+MC
end

if isfield(toml_data.shimming.opt_rules,'FreezePM')
  SHIMMING_OPT.FreezePM=toml_data.shimming.opt_rules.FreezePM;
else
  SHIMMING_OPT.FreezePM=true;
end

if isfield(toml_data.shimming.opt_rules,'Local_Var_input')
  SHIMMING_OPT.Local_Var_input=toml_data.shimming.opt_rules.Local_Var_input;
else
  SHIMMING_OPT.Local_Var_input=1;  %Default: 1 deg
end

if isfield(toml_data.shimming.opt_rules,'MC_extraction')
  SHIMMING_OPT.MC_extraction=toml_data.shimming.opt_rules.MC_extraction;
else
  SHIMMING_OPT.MC_extraction=1000;  %Default: 1000
end

if isfield(toml_data.shimming.opt_rules,'MaxPM_added')
  SHIMMING_OPT.MaxPM_added=toml_data.shimming.opt_rules.MaxPM_added;
else
  SHIMMING_OPT.MaxPM_added=0;
end

return
end



function [ierr,SHIMMING_GEO] = input_shimming_geo(toml_data,SHIMMING_GEO,scale)
ierr=0;
if ~isfield(toml_data,'shimming')
    fprintf('Field [shimming] not present\n');
    ierr=1;
    return
end
if ~isfield(toml_data.shimming,'pm')
    fprintf('Field [shimming.pm] not present\n');
    ierr=1;
    return
end
if ~isfield(toml_data.shimming.pm,'radius')
    fprintf('Field [shimming.pm.radius] not present\n');
    ierr=1;
    return
end
if ~isfield(toml_data.shimming.pm,'Nsector_available')
    fprintf('Field [shimming.pm.Nsector_available] not present\n');
    ierr=1;
    return
end

if ~isfield(toml_data.shimming.pm,'sector_type')
    fprintf('Field [shimming.pm.sector_type] not present\n');
    ierr=1;
    return
end

if ~isfield(toml_data.shimming.pm,'Nslot_per_sector')
    fprintf('Field [shimming.pm.Nslot_per_sector] not present\n');
    ierr=1;
    return
end

if ~isfield(toml_data.shimming.pm,'ring_Zposition')
    fprintf('Field [shimming.pm.ring_Zposition] not present\n');
    ierr=1;
    return
end
SHIMMING_GEO.Raggio_shim=toml_data.shimming.pm.radius*scale;
SHIMMING_GEO.Nsector_available=toml_data.shimming.pm.Nsector_available;
SHIMMING_GEO.Nslot_per_sector=toml_data.shimming.pm.Nslot_per_sector;
SHIMMING_GEO.sector_type=toml_data.shimming.pm.sector_type;

if SHIMMING_GEO.sector_type == 1
% settore rettangolare
  if ~isfield(toml_data.shimming.pm,'sector_width')
      fprintf('Field [shimming.pm.sector_width] not present\n');
      ierr=1;
      return
  end
  SHIMMING_GEO.Ampiezza_settore=toml_data.shimming.pm.sector_width*scale;
elseif SHIMMING_GEO.sector_type == 2
% settore ad arco
  if ~isfield(toml_data.shimming.pm,'sector_angular_width')
      fprintf('Field [shimming.pm.sector_angular_width] not present\n');
      ierr=1;
      return
  end
  SHIMMING_GEO.Ampiezza_angolare_settore=toml_data.shimming.pm.sector_angular_width;
end

SHIMMING_GEO.ring_Zposition=toml_data.shimming.pm.ring_Zposition*scale;
SHIMMING_GEO.Nring_tot=length(SHIMMING_GEO.ring_Zposition);

Dang_shim=360./SHIMMING_GEO.Nsector_available;
aus=0:1:SHIMMING_GEO.Nsector_available-1;
Pos_Angular_shim=Dang_shim*aus;
% Structure which keep trace of position filled with magnets (the value corresponds to the Run number)
SHIMMING_GEO.MatrixShimming=zeros(SHIMMING_GEO.Nring_tot,SHIMMING_GEO.Nsector_available,SHIMMING_GEO.Nslot_per_sector);  %Matrice che conterrà posizioni occupate
%
if SHIMMING_GEO.sector_type == 1
  DV_shim=SHIMMING_GEO.Ampiezza_settore/SHIMMING_GEO.Nslot_per_sector;   %Distanza di separazione tra magneti del settore (v locale)
  SHIMMING_GEO.Xslot=zeros(SHIMMING_GEO.Nsector_available,SHIMMING_GEO.Nslot_per_sector);  %position X of each slot of the sectors
  SHIMMING_GEO.Yslot=zeros(SHIMMING_GEO.Nsector_available,SHIMMING_GEO.Nslot_per_sector);  %position Y of each slot of the sectors
  for Ns=1:SHIMMING_GEO.Nsector_available
    ang=Pos_Angular_shim(Ns)/180*pi;
    xb_sector=SHIMMING_GEO.Raggio_shim*cos(ang);
    yb_sector=SHIMMING_GEO.Raggio_shim*sin(ang);
    drif(1,1)=xb_sector;
    drif(1,2)=yb_sector;
    drif(1,3)=0.0;
    drif(2,1)=xb_sector;
    drif(2,2)=yb_sector;
    drif(2,3)=1.0;
    x2_sector=1.2*SHIMMING_GEO.Raggio_shim*cos(ang);
    y2_sector=1.2*SHIMMING_GEO.Raggio_shim*sin(ang);
    drif(3,1)=x2_sector;
    drif(3,2)=y2_sector;
    drif(3,3)=0.0;
%
    for Nm=1:SHIMMING_GEO.Nslot_per_sector
      mm=mod(SHIMMING_GEO.Nslot_per_sector,2);
      if mm==0
% pari
        Nsub=SHIMMING_GEO.Nslot_per_sector/2+0.5;
      else
% dispari
        Nsub=fix(SHIMMING_GEO.Nslot_per_sector/2)+1;
      end
      uloc=0.0;
      vloc=(Nm-Nsub)*DV_shim;
      wloc=0.0;
      [xxs,yys,~] = util.local_to_global(uloc,vloc,wloc,drif);
      SHIMMING_GEO.Xslot(Ns,Nm)=xxs;
      SHIMMING_GEO.Yslot(Ns,Nm)=yys;
    end
  end
elseif SHIMMING_GEO.sector_type == 2
  Dalfa_shim=SHIMMING_GEO.Ampiezza_angolare_settore/SHIMMING_GEO.Nslot_per_sector;   %Angolo in gradi di separazione tra magneti del settore
  SHIMMING_GEO.angoloslot=zeros(SHIMMING_GEO.Nsector_available,SHIMMING_GEO.Nslot_per_sector);  %Angular position of each slot of the sectors
  for Ns=1:SHIMMING_GEO.Nsector_available
    for Nm=1:SHIMMING_GEO.Nslot_per_sector
      mm=mod(SHIMMING_GEO.Nslot_per_sector,2);
      if mm==0
        Nsub=SHIMMING_GEO.Nslot_per_sector/2+0.5;
        SHIMMING_GEO.angoloslot(Ns,Nm)=Pos_Angular_shim(Ns)+(Nm-Nsub)*Dalfa_shim;
      else
        Nsub=fix(SHIMMING_GEO.Nslot_per_sector/2)+1;
        SHIMMING_GEO.angoloslot(Ns,Nm)=Pos_Angular_shim(Ns)+(Nm-Nsub)*Dalfa_shim;
      end
    end
  end
end
return
end



function [SHIMMING_OPT] = define_PM_positions(SHIMMING_OPT,SHIMMING_GEO)
%----------------------------------------------------------------------
% Define PM positions in the considered optimization run
%----------------------------------------------------------------------
ii=0;
for N1=1:SHIMMING_OPT.Nring_used
  Nr=SHIMMING_OPT.ring_to_be_used(N1);   %Number of used Ring
  for N2=1:SHIMMING_OPT.Nsector_used
    Ns=SHIMMING_OPT.sector_to_be_used(N2);
    for N3=1:SHIMMING_OPT.Nslot_used
      Nm=SHIMMING_OPT.slot_to_be_used(N3);
      if SHIMMING_GEO.MatrixShimming(Nr,Ns,Nm) == 0
        ii=ii+1;
        if SHIMMING_GEO.sector_type == 1
% Settori rettangolari
          SHIMMING_OPT.PM_posX(ii,1)=SHIMMING_GEO.Xslot(Ns,Nm);
          SHIMMING_OPT.PM_posY(ii,1)=SHIMMING_GEO.Yslot(Ns,Nm);
          SHIMMING_OPT.PM_posZ(ii,1)=SHIMMING_GEO.ring_Zposition(Nr);
          SHIMMING_OPT.RingIndex(ii,1)=Nr;
          SHIMMING_OPT.SectorIndex(ii,1)=Ns;
          SHIMMING_OPT.PositionIndex(ii,1)=Nm;
        elseif SHIMMING_GEO.sector_type == 2
% Settori ad arco
          angolo=SHIMMING_GEO.angoloslot(Ns,Nm);
          SHIMMING_OPT.PM_posX(ii,1)=SHIMMING_GEO.Raggio_shim*cos(angolo/180*pi);
          SHIMMING_OPT.PM_posY(ii,1)=SHIMMING_GEO.Raggio_shim*sin(angolo/180*pi);
          SHIMMING_OPT.PM_posZ(ii,1)=SHIMMING_GEO.ring_Zposition(Nr);
          SHIMMING_OPT.RingIndex(ii,1)=Nr;
          SHIMMING_OPT.SectorIndex(ii,1)=Ns;
          SHIMMING_OPT.PositionIndex(ii,1)=Nm;
        end
      end
    end
  end
end
SHIMMING_OPT.Ndipoli_tot_shim_max=ii;   %Numero massimo di PM che possono essere aggiunti con questo Run di ottimizzazione
return
end




function [MAGNETI_GEO] = build_dipole_shim(PM_presence,dir_mag_shim,MAGNETI_GEO,SHIMMING_OPT,SHIMMING_GEO)
%----------------------------------------------------------------------
% Input dati magneti shimming
%----------------------------------------------------------------------
Nmax=SHIMMING_OPT.Ndipoli_tot_shim_max;
MAGNETI_GEO.xdip=zeros(Nmax,1);
MAGNETI_GEO.ydip=zeros(Nmax,1);
MAGNETI_GEO.zdip=zeros(Nmax,1);
MAGNETI_GEO.angle=zeros(Nmax,1);
MAGNETI_GEO.cubo_dimU2=zeros(Nmax,1);
MAGNETI_GEO.cubo_dimV2=zeros(Nmax,1);
MAGNETI_GEO.cubo_dimW2=zeros(Nmax,1);
MAGNETI_GEO.mat_number=zeros(Nmax,1);
MAGNETI_GEO.Ndipoli_tot=0;
%
for ii=1:Nmax
  if PM_presence(ii) > 0
    MAGNETI_GEO.Ndipoli_tot=MAGNETI_GEO.Ndipoli_tot+1;
    MAGNETI_GEO.xdip(MAGNETI_GEO.Ndipoli_tot,1)=SHIMMING_OPT.PM_posX(ii,1);
    MAGNETI_GEO.ydip(MAGNETI_GEO.Ndipoli_tot,1)=SHIMMING_OPT.PM_posY(ii,1);
    MAGNETI_GEO.zdip(MAGNETI_GEO.Ndipoli_tot,1)=SHIMMING_OPT.PM_posZ(ii,1);
    MAGNETI_GEO.angle(MAGNETI_GEO.Ndipoli_tot,1)=dir_mag_shim(ii,1);
    MAGNETI_GEO.cubo_dimU2(MAGNETI_GEO.Ndipoli_tot,1)=SHIMMING_OPT.cubo_dimU2_shim_ref;
    MAGNETI_GEO.cubo_dimV2(MAGNETI_GEO.Ndipoli_tot,1)=SHIMMING_OPT.cubo_dimV2_shim_ref;
    MAGNETI_GEO.cubo_dimW2(MAGNETI_GEO.Ndipoli_tot,1)=SHIMMING_OPT.cubo_dimW2_shim_ref;
    MAGNETI_GEO.mat_number(MAGNETI_GEO.Ndipoli_tot,1)=SHIMMING_OPT.PM_material;
  end
end
return
end


function [MAGNETI_GEO,SHIMMING_GEO] = build_dipole_shim_end(PM_presence,dir_mag_shim,MAGNETI_GEO,SHIMMING_OPT,SHIMMING_GEO)
MAGNETI_GEO.Ndipoli_tot=0;
for ii=1:SHIMMING_OPT.Ndipoli_tot_shim_max
  if PM_presence(ii) > 0
    Nr=SHIMMING_OPT.RingIndex(ii,1);
    Ns=SHIMMING_OPT.SectorIndex(ii,1);
    Nm=SHIMMING_OPT.PositionIndex(ii,1);
    if SHIMMING_GEO.MatrixShimming(Nr,Ns,Nm) == 0
      MAGNETI_GEO.Ndipoli_tot=MAGNETI_GEO.Ndipoli_tot+1;
      MAGNETI_GEO.xdip(MAGNETI_GEO.Ndipoli_tot,1)=SHIMMING_OPT.PM_posX(ii,1);
      MAGNETI_GEO.ydip(MAGNETI_GEO.Ndipoli_tot,1)=SHIMMING_OPT.PM_posY(ii,1);
      MAGNETI_GEO.zdip(MAGNETI_GEO.Ndipoli_tot,1)=SHIMMING_OPT.PM_posZ(ii,1);
      MAGNETI_GEO.angle(MAGNETI_GEO.Ndipoli_tot,1)=dir_mag_shim(ii,1);
      MAGNETI_GEO.cubo_dimU2(MAGNETI_GEO.Ndipoli_tot,1)=SHIMMING_OPT.cubo_dimU2_shim_ref;
      MAGNETI_GEO.cubo_dimV2(MAGNETI_GEO.Ndipoli_tot,1)=SHIMMING_OPT.cubo_dimV2_shim_ref;
      MAGNETI_GEO.cubo_dimW2(MAGNETI_GEO.Ndipoli_tot,1)=SHIMMING_OPT.cubo_dimW2_shim_ref;
      MAGNETI_GEO.mat_number(MAGNETI_GEO.Ndipoli_tot,1)=SHIMMING_OPT.PM_material;
      SHIMMING_GEO.MatrixShimming(Nr,Ns,Nm)=SHIMMING_OPT.Run;
    end
  end
end
return
end


function f = define_handle_function(x_input,MAGNETI_GEO,TEMPERATURE,MAGNETI_STATO,MATERIALI,SIMUL_DATA,...
                           SHIMMING_OPT,SHIMMING_GEO,POINTS,ideal_dipole,Jresidua_magneti,...
                           PM_presence_save,variable_conf,Mex_FORTRAN)

if SIMUL_DATA.reaction || SIMUL_DATA.NL
  f = @(x_input) deviation_in_sphere3(x_input,MAGNETI_GEO,TEMPERATURE,MAGNETI_STATO,MATERIALI,SIMUL_DATA,...
                                              SHIMMING_OPT,SHIMMING_GEO,POINTS,...
                                              PM_presence_save,variable_conf);
else
  if Mex_FORTRAN
    nvars=int32(length(x_input));
    Nmax=int32(SHIMMING_OPT.Ndipoli_tot_shim_max);
    if strcmpi(SHIMMING_OPT.PM_AngleVar_type,'C')
      PM_AngleVar_type=int32(1);
      PM_AngleVar_step=0;
    elseif strcmpi(SHIMMING_OPT.PM_AngleVar_type,'D')
      PM_AngleVar_type=int32(2);
      PM_AngleVar_step=SHIMMING_OPT.PM_AngleVar_step;
    end
    if strcmpi(SHIMMING_OPT.DevOpt,'DEV1')
        DevOpt=1;
    elseif strcmpi(SHIMMING_OPT.DevOpt,'DEV2')
        DevOpt=2;
    elseif strcmpi(SHIMMING_OPT.DevOpt,'DEV3')
        DevOpt=3;
    elseif strcmpi(SHIMMING_OPT.DevOpt,'dB')
        DevOpt=4;
    end
    DevOpt=int32(DevOpt);
    if strcmpi(SIMUL_DATA.Bcomponent,'x')
      Bcomponent=1;
    elseif strcmpi(SIMUL_DATA.Bcomponent,'y')
      Bcomponent=2;
    elseif strcmpi(SIMUL_DATA.Bcomponent,'z')
      Bcomponent=3;
    elseif strcmpi(SIMUL_DATA.Bcomponent,'mag')
      Bcomponent=0;
    end
    Bcomponent=int32(Bcomponent);
    if variable_conf
        var_conf=int32(1);
    else
        var_conf=int32(0);
    end
    f = @(x_input) objective_ideal_Mex(x_input,SHIMMING_OPT,POINTS,ideal_dipole,Jresidua_magneti,...
                                 PM_presence_save,nvars,Nmax,PM_AngleVar_type,PM_AngleVar_step,...
                                 DevOpt,Bcomponent,var_conf);
  else
    f = @(x_input) objective_ideal_Matlab(x_input,SIMUL_DATA,SHIMMING_OPT,POINTS,ideal_dipole,Jresidua_magneti,...
                                 PM_presence_save,variable_conf);
  end
end
return
end

function deviation = objective_ideal_Mex(x_input,SHIMMING_OPT,POINTS,ideal_dipole,Jresidua_magneti,...
                     PM_presence_save,nvars,Nmax,PM_AngleVar_type,PM_AngleVar_step,...
                     DevOpt,Bcomponent,var_conf)
npar=size(x_input,1);                                          
deviation=zeros(npar,1);
for np=1:npar
  [deviation(np)] = dipole_effect_interface(nvars,x_input(np,:),PM_AngleVar_type,...
                PM_AngleVar_step,SHIMMING_OPT.PM_posX,SHIMMING_OPT.PM_posY,SHIMMING_OPT.PM_posZ,...
                SHIMMING_OPT.cubo_dimU2_shim_ref,...
                SHIMMING_OPT.cubo_dimV2_shim_ref,...
                SHIMMING_OPT.cubo_dimW2_shim_ref,...
                SHIMMING_OPT.B5,DevOpt,int32(POINTS.Npoint),POINTS.xp,POINTS.yp,POINTS.zp,...
                Bcomponent,Nmax,...
                int32(PM_presence_save),var_conf,Jresidua_magneti,int32(ideal_dipole));
end
return
end

function deviation = objective_ideal_Matlab(x_input,SIMUL_DATA,SHIMMING_OPT,POINTS,ideal_dipole,Jresidua_magneti,...
                     PM_presence_save,variable_conf)
npar=size(x_input,1);
deviation=zeros(npar,1);
for np=1:npar
  deviation(np) = dipole_effect(x_input(np,:),SHIMMING_OPT,POINTS,SIMUL_DATA,Jresidua_magneti,...
                  PM_presence_save,variable_conf,ideal_dipole);
end
return
end



function deviation = dipole_effect(x_input,SHIMMING_OPT,POINTS,SIMUL_DATA,J,...
                     PM_presence_save,variable_conf,ideal_dipole)
Nmax=length(PM_presence_save);
PM_presence=PM_presence_save;
if strcmpi(SHIMMING_OPT.PM_AngleVar_type,'C')
  dir_mag_shim(PM_presence>0)=x_input;
elseif strcmpi(SHIMMING_OPT.PM_AngleVar_type,'D')
  dir_mag_shim(PM_presence>0)=(x_input-1)*SHIMMING_OPT.PM_AngleVar_step;
end
dir_mag_shim=transpose(dir_mag_shim);
if variable_conf
    PM_presence(dir_mag_shim>=360)=0;
end
xdip=zeros(Nmax,1);
ydip=zeros(Nmax,1);
zdip=zeros(Nmax,1);
angle=zeros(Nmax,1);
cubo_dimU2=zeros(Nmax,1);
cubo_dimV2=zeros(Nmax,1);
cubo_dimW2=zeros(Nmax,1);
Ndipoli_tot=0;
%
for ii=1:Nmax
  if PM_presence(ii) > 0
    Ndipoli_tot=Ndipoli_tot+1;
    xdip(Ndipoli_tot,1)=SHIMMING_OPT.PM_posX(ii,1);
    ydip(Ndipoli_tot,1)=SHIMMING_OPT.PM_posY(ii,1);
    zdip(Ndipoli_tot,1)=SHIMMING_OPT.PM_posZ(ii,1);
    angle(Ndipoli_tot,1)=dir_mag_shim(ii,1);
    cubo_dimU2(Ndipoli_tot,1)=SHIMMING_OPT.cubo_dimU2_shim_ref;
    cubo_dimV2(Ndipoli_tot,1)=SHIMMING_OPT.cubo_dimV2_shim_ref;
    cubo_dimW2(Ndipoli_tot,1)=SHIMMING_OPT.cubo_dimW2_shim_ref;
  end
end
%
if Ndipoli_tot > 0
  if ideal_dipole==1
%--------Dipolo ideale---------------------------      
    BFIELD.Bx5=zeros(POINTS.Npoint,1);
    BFIELD.By5=zeros(POINTS.Npoint,1);
    BFIELD.Bz5=zeros(POINTS.Npoint,1);
    emme_tot=J.*cubo_dimU2(1:Ndipoli_tot,1).*...
                cubo_dimV2(1:Ndipoli_tot,1).*...
                cubo_dimW2(1:Ndipoli_tot,1);
    emme(1,:)=emme_tot.*cos(angle(1:Ndipoli_tot,1)/180*pi);
    emme(2,:)=emme_tot.*sin(angle(1:Ndipoli_tot,1)/180*pi);
    emme(3,:)=0;
    for nd=1:Ndipoli_tot
      erre(1,:)=POINTS.xp(:,1)-xdip(nd,1);
      erre(2,:)=POINTS.yp(:,1)-ydip(nd,1);
      erre(3,:)=POINTS.zp(:,1)-zdip(nd,1);
      erremod=vecnorm(erre,2,1);
      prod=sum(emme(:,nd).*erre,1);
      b1=(3*erre.*(prod./(erremod.^5))-emme(:,nd)./(erremod.^3))/(4*pi);
      BFIELD.Bx5(:,1)=BFIELD.Bx5(:,1)+transpose(b1(1,:));
      BFIELD.By5(:,1)=BFIELD.By5(:,1)+transpose(b1(2,:));
      BFIELD.Bz5(:,1)=BFIELD.Bz5(:,1)+transpose(b1(3,:));
    end
    B5 = util.estrai_output(SIMUL_DATA,BFIELD);
  else
%--------Dipolo con fattore di forma---------------------------      
    [BFIELD.Bx5,BFIELD.By5,BFIELD.Bz5] = c_field(POINTS.Npoint,POINTS.xp,POINTS.yp,POINTS.zp,...
        Ndipoli_tot,xdip,ydip,zdip,angle,cubo_dimU2,cubo_dimV2,cubo_dimW2,J);
    B5 = util.estrai_output(SIMUL_DATA,BFIELD);
  end
else
  B5=zeros(length(SHIMMING_OPT.B5),1);
end
B5_tot=SHIMMING_OPT.B5+B5;
if strcmpi(SHIMMING_OPT.DevOpt,'DEV1')
  [~,~,~,deviation,~] = util.variability(B5_tot);
elseif strcmpi(SHIMMING_OPT.DevOpt,'DEV2')
  [~,~,~,~,deviation] = util.variability(B5_tot);
elseif strcmpi(SHIMMING_OPT.DevOpt,'DEV3')
  [~,~,~,deviation] = util.variability3(B5_tot);
elseif strcmpi(SHIMMING_OPT.DevOpt,'dB')
  [~,~,deviation] = util.variability_delta(B5_tot);
end
return
end


function [Bx5,By5,Bz5] = c_field(Npoint,xp,yp,zp,Ndipoli_tot,xdip,ydip,zdip,...
    angle,cubo_dimU2,cubo_dimV2,cubo_dimW2,J)
  Hx5=zeros(Npoint,1);
  Hy5=zeros(Npoint,1);
  Hz5=zeros(Npoint,1);
  for nd=1:Ndipoli_tot
    U2(1)=sin(pi/180.*angle(nd,1));
    U2(2)=-cos(pi/180.*angle(nd,1));
    U2(3)=0;
    [Hx5,Hy5,Hz5]=f_plus2_par(Hx5,Hy5,Hz5,xdip(nd,1),ydip(nd,1),zdip(nd,1),U2,...
         cubo_dimU2(nd,1),cubo_dimV2(nd,1),cubo_dimW2(nd,1),J,xp,yp,zp);
  end
%  Bx5=Mu0*Hx5;
%  By5=Mu0*Hy5;
%  Bz5=Mu0*Hz5;
  Bx5=Hx5;
  By5=Hy5;
  Bz5=Hz5;
return
end


%--------------------------------------------------------------------
% Dipole Plus parallelo (Hegel-Herbert)
%--------------------------------------------------------------------
function [Hx5,Hy5,Hz5]=f_plus2_par(Hx5,Hy5,Hz5,xdip,ydip,zdip,U2,dimU,dimV,dimW,valore_Jr,xp,yp,zp)
%  Sistema magnete rispetto a master
  drif(1,1)=xdip;
  drif(1,2)=ydip;
  drif(1,3)=zdip;
  drif(2,1)=xdip;
  drif(2,2)=ydip;
  drif(2,3)=zdip+dimW/2;
  drif(3,1)=xdip+U2(1);
  drif(3,2)=ydip+U2(2);
  drif(3,3)=zdip;

%coord. punto di calcolo nel sistema magnete
  [uP,vP,wP] = util.global_to_local_par(xp,yp,zp,drif);

%Componenti B in sistema locale
  dd=length(xp);
  Hu=zeros(dd,1);
  Hv=zeros(dd,1);
  Hw=zeros(dd,1);
  for k=1:2
    for l=1:2
      for m=1:2
        a=sqrt((uP+(-1).^k*dimU/2).^2+(vP+(-1).^l*dimV/2).^2+(wP+(-1).^m.*dimW/2).^2);
        Hu=Hu+(-1).^(k+l+m).*log(wP+(-1).^m.*dimW/2+a);
        Hw=Hw+(-1).^(k+l+m).*log(uP+(-1).^k.*dimU/2+a);
        a1=vP+(-1).^l.*dimV/2;
        a2=uP+(-1).^k.*dimU/2;
        b1=abs(uP+(-1).^k.*dimU/2).*(wP+(-1).^m.*dimW/2);
        b2=abs(vP+(-1).^l.*dimV/2).*a;
        a3=atan(b1./b2);
        Hv=Hv-(-1).^(k+l+m).*sign(a1).*sign(a2).*a3;
%        Hv=Hv-(-1).^(k+l+m).*(a1.*a2)./(abs(a1).*abs(a2)).*a3;
      end
    end
  end
  coef=valore_Jr./(4*pi);
%  Mu0=4e-7*pi;
%  Hu=Hu.*coef/Mu0;
%  Hv=Hv.*coef/Mu0;
%  Hw=Hw.*coef/Mu0;

  Hu=Hu.*coef;
  Hv=Hv.*coef;
  Hw=Hw.*coef;

  [Hx(:,1),Hy(:,1),Hz(:,1)] = util.vector_local_to_global_par(Hu,Hv,Hw,drif);
  Hx5(:,1)=Hx5(:,1)+Hx(:,1);
  Hy5(:,1)=Hy5(:,1)+Hy(:,1);
  Hz5(:,1)=Hz5(:,1)+Hz(:,1);
end






function deviation = deviation_in_sphere3(x_input,MAGNETI_GEO,TEMPERATURE,MAGNETI_STATO,MATERIALI,SIMUL_DATA,...
                                                  SHIMMING_OPT,SHIMMING_GEO,POINTS,...
                                                  PM_presence_save,variable_conf)

[dir_mag_shim,PM_presence] = from_input_to_PM(x_input,SHIMMING_OPT,PM_presence_save,variable_conf);

%------------------------------------------------------
%  Input geometrico configurazione shimming
%------------------------------------------------------
[MAGNETI_GEO] = build_dipole_shim(PM_presence,dir_mag_shim,MAGNETI_GEO,SHIMMING_OPT,SHIMMING_GEO);

if MAGNETI_GEO.Ndipoli_tot > 0
%-------------------------------------------------------------------
%  Assegnazione parametri magnetici per PM di configurazione shimming
%-------------------------------------------------------------------
  MAGNETI_STATO.Temperature_magneti=ones(MAGNETI_GEO.Ndipoli_tot,1)*TEMPERATURE.Tactual;
  for n=1:MATERIALI.Nlist
    mat_number=MATERIALI.Lista(n,1);
    Jresidua_relativo(mat_number,1)=1.0;   %For the DET simulations the JH curves are not rescaled
  end
  [MAGNETI_STATO] = dipoles_sub.assegna_valori_dipoles(MAGNETI_GEO,MATERIALI,MAGNETI_STATO,Jresidua_relativo);
  recompute=true;
  first=true;
% Initialization
  L=0;
  U=0;
  P=0;
  Tnoto2=0;
  output_JHmag=true;
  [~,~,~,~,BFIELD,MAGNETI_STATO] = dipoles_sub.output_dipoles(first,SIMUL_DATA.reaction,SIMUL_DATA.NL,...
      recompute,MAGNETI_GEO,MAGNETI_STATO,MATERIALI,POINTS,L,U,P,Tnoto2,SHIMMING_OPT.Mu0,output_JHmag);
  B5 = util.estrai_output(SIMUL_DATA,BFIELD);
else
  B5=zeros(length(SHIMMING_OPT.B5),1);
end    
B5_tot=SHIMMING_OPT.B5+B5;

if strcmpi(SHIMMING_OPT.DevOpt,'DEV1')
  [~,~,~,deviation,~] = util.variability(B5_tot);
elseif strcmpi(SHIMMING_OPT.DevOpt,'DEV2')
  [~,~,~,~,deviation] = util.variability(B5_tot);
elseif strcmpi(SHIMMING_OPT.DevOpt,'DEV3')
  [~,~,~,deviation] = util.variability3(B5_tot);
elseif strcmpi(SHIMMING_OPT.DevOpt,'dB')
  [~,~,deviation] = util.variability_delta(B5_tot);
end

return
end