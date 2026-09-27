% change the name of config file for the run
configName_woExt = 'CC';
%configName_woExt = 'CC3Phase';
%configName_woExt = 'CC_Real'
configName_woExt = 'TwoFields';
%%%%%%%%%%%%%%%%%
single_vfs_on = 0; % 
% for single vfs, cI = -1 -> last cI in the config file. Other values can
% be added
cIs = [-1];
cIs = [0.32, 0.44, -1];

%%%%%%%%%%%%%%%%%
all_vfs_on = 1; %
% creates the plots and for each method runs over all cIs


imf = IsoMeanField;
imf = imf.Read_IsoMeanField(configName_woExt);
%cI = -1; % if -1 it uses the cIMax in the class
if (single_vfs_on)
    b_compute_Diff = 1;
    compute_sigma_versionToo = 1;
    cI_sz = length(cIs);
    for i = 1:cI_sz
        [hos, pjos, Cs, As, fs, cm_max] = imf.Compute_1_Volumefraction(cIs(i), b_compute_Diff, compute_sigma_versionToo);
    end
end

if (all_vfs_on)
    b_plot = 1;
    [hos_cm_ci, pjos_cm_ci_matj, Cs_cm_ci, As_cm_ci, cIs, fss, num_cIs, cm_max] = ...
                    imf.Compute_All_Volumefractions(b_plot);
end
fclose('all');