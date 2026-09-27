% main file for MT (eq to CCA method) thermomechanical 3D + 2D TI
% calculations. 

% cI below is the chosen inclusion vf.
% inputName refers to the file that include the matrix & inclusion
% properties

inputName = 'IsoTIso_test';

% DD -> Dilute
% MT -> Mori Tanaka
% CCA_energies  -> uses U_ene and K_ene (energies) from Hill as much
% CCA_Gm        -> uses Gm (I think consistent with MT and Eshelby
% CCA_K         -> first calculates K then l, EL, nuL calculated
methodNames = {'DD', 'MT', 'CCA_energies', 'CCA_Gm', 'CCA_K'};
%methodNames = {'CCA_energies', 'CCA_Gm', 'CCA_K'};
num_methods = length(methodNames);

preValStr = cell(0); preHeader = cell(0);
preValStr{1} = 'MT';
preHeader{1} = 'method';
delim = ',';

fid = fopen([inputName, '.txt'], 'r');
cI = 0.23905;
% matrix SiC, inclusion B4C
mode = 21; % plane strain
hasThermal_abcd = 1;
fullInitiation = 1;
isMT = 1;

cI = fscanf(fid, '%g', 1);
fs = [1 - cI, cI];
vf = cI;
num_mat = fscanf(fid, '%d', 1);
line = fgetl(fid);
pjs = cell(num_mat, 1);

% reading input materials
fidmi = fopen([inputName, '_matIn.csv'], 'w');

for j = 1:num_mat
    tti = IsoTIso;
    line = fgetl(fid);
    [labels, numbers] = genTurnString2_Labels_numbers(line);
    [pjs{j}, propertyValues{j}, propertyHeader] = tti.Initialize(labels, numbers, mode, hasThermal_abcd, fullInitiation, fidmi, j);
end
fclose(fidmi);

fn = [inputName, '_mat_star.csv'];
fidmo = fopen(fn, 'w');
fids_ab = cell(num_mat);
for j = 1:num_mat
    fn = [inputName, '_mat_abcd_', num2str(j), '.csv'];
    fids_ab{j} = fopen(fn, 'w');
end

for mi = 1:num_methods
    methodName = methodNames{mi}
    preValStr{1} = methodName;
    ho = IsoTIso;
    pjsWorking = pjs;
    %ABs = pjsWorking{1}.A_K_mu_muL
    %abs = pjsWorking{1}.a_b_bL
    %c_d_d3D = pjsWorking{1}.c_d_d3D
    %cL_d3DL = pjsWorking{1}.cL_d3DL

    %[ho, pjsWorking] = ho.Compute_thermomech_HCL_MTDD(hasThermal_abcd, pjsWorking, fs, isMT);
    [ho, pjsWorking] = ho.Compute_thermomech_DD_MT_CCA(hasThermal_abcd, pjsWorking, fs, methodName);
    printHeader = (mi == 1);
    [values_star, values_ABab, headerProperties, header_ABab] = ho.getValuesHeader_PropertiesStar_ABab(pjsWorking, vf, printHeader);
    genPrintHeaderValues(values_star, headerProperties, fidmo, printHeader, preValStr, preHeader, delim);
    for j = 1:num_mat
        genPrintHeaderValues(values_ABab{j}, header_ABab, fids_ab{j}, printHeader, preValStr, preHeader, delim);
    end
end

fclose(fidmo);
for j = 1:num_mat
    fclose(fids_ab{j});
end
