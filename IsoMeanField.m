classdef IsoMeanField
    properties
        baseName; % it's used to create all needed file names

        verbose = 1; % outputs on screen are one
        cIVerbose = 0.02; % inclusion volume fraction for which we want the verbose output
        % mode 3: 3D
        % mode 21: plane strain
        % mode 22: plane stress
        mode = 21;
        hasThermal_abcd = 1; % has a, b, c, d
        
        % number of inclusions (number of materials = number of inclusions
        % + 1)
        num_inc = 1;
        num_mat = 2; % num_inc + 1
        % relative volume fracture of inclusion phases among themselves:
        % for 1 inclusion type, this is 1
        % for two inclusions with 50% each inclusion type, this is [0.5,
        % 0.5], if the first one is 60% ,this is [0.6, 0.4]
        xis = 1;
        
        % cell of IsoTIso: 
        % 1 -> matrix properties, > 1 inclusions
        pjs;
        % pjs{j}, propertyValues{j}, propertyHeader are property class,
        % property values, and property names
        propertyValues;
        propertyHeader;
        
        % 0 & 1 -> are for K an mu
        % muL, HCL ... s's start from the index below
        flds2Homog_HCL_st = 3;
        % this is the total size of fields to be homogenized 
        para_sz = 2;
        % para_all_phases indexed as {j}(1 -> K), (2 -> mu), ..., j is
        para_all_phases = cell(0);
        HCLlike_sz = 0; % para_sz = flds2Homog_HCL_st + HCLlike_sz
        K_M, mu_M;

        % size para_sz
        s_M; % this are Eshelby for the material (K, mu, muL, HCL, ...) muL, HCL may not be relevant
    
        %%% indices and names for output of different methods
        i_Voigt = 1;
        i_Reuss = 2;
        i_HS_plus = 3;
        i_HS_minus = 4;
        i_DD_epsilon = 5;
        i_DD_sigma = 6;
        i_MT_epsilon = 7;
        i_SC = 8;
        i_Diff_epsilon = 9;
        i_Diff_sigma = 10;
        i_MT_sigma = 11;
        names = {'Voigt', 'Reuss', 'HS+', 'HS-', 'DD-espilon', 'DD-sigma', 'MT', 'SC', 'Diff', 'Diff-sigma', 'MT-sigma'};
        namesLatex = {'Voigt', 'Reuss', 'HS+', 'HS-', 'DD: $$E$$', 'DD: $$\Sigma$$', 'MT', 'SC', 'Diff', 'Diff: $$\Sigma$$', 'MT: $$\Sigma$$'};
        
        % number of C types computed
        i_max = 11;
        
        % for SC the initial implementation did not have the correction
        % term. The flag below allows it to be with the correction (i.e.
        % like HS). If 0, it does not have <A>^-1 term (correction)
        % UPDATE: 03/14/2024 -> Do not change this to 0. It seems the
        % update make the convergence smoother and even some cases prevent
        % nonconvergence
        use_corrections4SC = 1;
        fullInitiation = 1;
        delim = ',';
    
        cIMax = 0.5;
        delcI = 0.01; % 100 delCs to get to delC max
        maxNumIteration = 100;
        relTol = 1e-3;
        compute_sigma_versionToo = 0;
        plot_limymyM = 1;
        plot_SCtype_sigma = 0;
        plot_mat_abs_skip_cI01 = 1;

        plot_VoigtReuss = 1;
        plot_HS = 1;
        plot_DD_epsilon = 1;
        plot_DD_sigma = 1;
        plot_MT = 1;
        plot_SC = 1;
        plot_Diff = 1;
        plot_flags = [];

        closeFigs = 1; % only has one active plot
    end
    methods
        function objout = Read_IsoMeanField(obj, configName_woExt)
    
            if (nargin < 2)
                configName_woExt = 'CC';
            end
            cIs = [];
            configName = ['config/', configName_woExt, '.txt'];
            fid = fopen(configName, 'r');
            if (fid < 0)
                fprintf(1, 'Cannot open config file: %s', configName);
                pause;
            end
            buf = 'none';
            while (strcmp(buf, 'START') == 0)
                buf = fscanf(fid, '%s', 1);
            end
            buf = fscanf(fid, '%s', 1);
            obj.cIMax = fscanf(fid, '%f', 1);
            buf = fscanf(fid, '%s', 1);
            tmp = fscanf(fid, '%f', 1);
            if (tmp ~= 0)
                obj.delcI = tmp;
            end
            buf = fscanf(fid, '%s', 1);
            tmp = fscanf(fid, '%d', 1);
            if (tmp > 0)
                obj.maxNumIteration = tmp;
            end
            buf = fscanf(fid, '%s', 1);
            tmp = fscanf(fid, '%f', 1);
            if (tmp > 0)
                obj.relTol = tmp;
            end
            buf = fscanf(fid, '%s', 1);
            tmp = fscanf(fid, '%d', 1);
            if (tmp >= 0)
                obj.compute_sigma_versionToo = tmp;
            end
            buf = fscanf(fid, '%s', 1);
            tmp = fscanf(fid, '%d', 1);
            if (tmp >= 0)
                obj.plot_limymyM = tmp;
            end
            buf = fscanf(fid, '%s', 1);
            tmp = fscanf(fid, '%d', 1);
            if (tmp >= 0)
                obj.plot_SCtype_sigma = tmp;
            end
            buf = fscanf(fid, '%s', 1);
            tmp = fscanf(fid, '%d', 1);
            if (tmp >= 0)
                obj.plot_mat_abs_skip_cI01 = tmp;
            end

            buf = fscanf(fid, '%s', 1);
            tmp = fscanf(fid, '%d', 1);
            if (tmp >= 0)
                obj.plot_VoigtReuss = tmp;
            end
            buf = fscanf(fid, '%s', 1);
            tmp = fscanf(fid, '%d', 1);
            if (tmp >= 0)
                obj.plot_HS = tmp;
            end
            buf = fscanf(fid, '%s', 1);
            tmp = fscanf(fid, '%d', 1);
            if (tmp >= 0)
                obj.plot_DD_epsilon = tmp;
            end
            buf = fscanf(fid, '%s', 1);
            tmp = fscanf(fid, '%d', 1);
            if (tmp >= 0)
                obj.plot_DD_sigma = tmp;
            end
            buf = fscanf(fid, '%s', 1);
            tmp = fscanf(fid, '%d', 1);
            if (tmp >= 0)
                obj.plot_MT = tmp;
            end
            buf = fscanf(fid, '%s', 1);
            tmp = fscanf(fid, '%d', 1);
            if (tmp >= 0)
                obj.plot_SC = tmp;
            end
            buf = fscanf(fid, '%s', 1);
            tmp = fscanf(fid, '%d', 1);
            if (tmp >= 0)
                obj.plot_Diff = tmp;
            end
            obj.plot_flags = zeros(1, obj.i_max);
            if (obj.plot_VoigtReuss)
                obj.plot_flags(obj.i_Voigt) = 1;
                obj.plot_flags(obj.i_Reuss) = 1;
            end
            if (obj.plot_HS)
                obj.plot_flags(obj.i_HS_plus) = 1;
                obj.plot_flags(obj.i_HS_minus) = 1;
            end
            if (obj.plot_DD_epsilon)
                obj.plot_flags(obj.i_DD_epsilon) = 1;
                obj.plot_flags(obj.i_DD_epsilon) = 1;
            end
            if (obj.plot_DD_sigma)
                obj.plot_flags(obj.i_DD_sigma) = 1;
                obj.plot_flags(obj.i_DD_sigma) = 1;
            end
            if (obj.plot_MT)
                obj.plot_flags(obj.i_MT_epsilon) = 1;
                if (obj.plot_SCtype_sigma)
                    obj.plot_flags(obj.i_MT_sigma) = 1;
                end
            end
            if (obj.plot_SC)
                obj.plot_flags(obj.i_SC) = 1;
            end
            if (obj.plot_SC)
                obj.plot_flags(obj.i_Diff_epsilon) = 1;
                if (obj.plot_SCtype_sigma)
                    obj.plot_flags(obj.i_Diff_sigma) = 1;
                end
            end

            obj.baseName = configName_woExt;

            %%%%%%%%%%%%%%%%%% previous part was in
            %%%%%%%%%%%%%%%%%% MAIN_Print_Plot_All_Cs_from_config before
            buf = fscanf(fid, '%s', 1);
            obj.mode = fscanf(fid, '%d', 1);
            
            buf = fscanf(fid, '%s', 1);
            obj.hasThermal_abcd = fscanf(fid, '%d', 1);
            
            buf = fscanf(fid, '%s', 1);
            obj.num_inc = fscanf(fid, '%d', 1);
            obj.num_mat = obj.num_inc + 1;
            obj.pjs = cell(1, obj.num_mat);
            for j = 1:obj.num_mat
                obj.pjs{j} = IsoTIso;
            end
            
            buf = fscanf(fid, '%s', 1); %matrix_pars
            line = fgetl(fid);
            [labels, numbers] = genTurnString2_Labels_numbers(line);

            rootName = obj.baseName;
            if (strcmp(rootName, 'none') == 0)
                [status,msg,msgID] = mkdir(rootName);
                rootName = [rootName, '/'];
            end
            fn = [rootName, 'InputMat_prop.csv'];
            fidmi = fopen(fn, 'w');
            j = 1;
            [obj.pjs{j}, obj.propertyValues{j}, obj.propertyHeader] = obj.pjs{j}.Initialize(labels, numbers, obj.mode, obj.hasThermal_abcd, obj.fullInitiation, fidmi, j);
            
            buf = fscanf(fid, '%s', 3); % inclusions xi	parameters
            obj.xis = zeros(1, obj.num_inc);
            for j = 2:obj.num_mat
                obj.xis(j - 1) = fscanf(fid, '%f', 1);
                line = fgetl(fid);
                [labels, numbers] = genTurnString2_Labels_numbers(line);
                [obj.pjs{j}, obj.propertyValues{j}, obj.propertyHeader] = obj.pjs{j}.Initialize(labels, numbers, obj.mode, obj.hasThermal_abcd, obj.fullInitiation, fidmi, j);
            end
            fclose(fidmi);
            fclose(fid);
    
            sum_xis = sum(obj.xis);
            if (sum_xis < 1e-4)
                obj.xis(1) = 1.0;
                sum_xis = sum(obj.xis);
            end
            obj.xis = 1.0 / sum_xis  * obj.xis;
    
            obj.para_all_phases = cell(1, obj.num_mat);
            for j = 1:obj.num_mat
                obj.para_all_phases{j} = obj.pjs{j}.get_Para_vals_4s();
            end
            para_M = obj.para_all_phases{1};
            obj.para_sz = length(para_M);
            obj.HCLlike_sz = obj.para_sz - obj.flds2Homog_HCL_st + 1;
            obj.K_M = para_M(1);
            obj.mu_M = para_M(2);
            [obj.s_M(1), obj.s_M(2)] = Kmu2_s1s2(obj.K_M, obj.mu_M, obj.mode);
            for pos = obj.flds2Homog_HCL_st:obj.para_sz
                p0 = para_M(pos);
                obj.s_M(pos) = f0fi_2ndOrderTen_Dilute(p0, p0, obj.mode);
            end
            objout = obj;
        end

        % cI is the absolute volume fraction, matrix will be cM = 1 - cI,
        % inclusion i absolute volume fraction will be xis(i) * cI,
        % absolute volume fractions will be listed as [cM, cInclusion1,
        % cInclusion2, ...] = [1 - cI, cI * xis(1), ...]
        function fs = GetAbsoluteVolumeFractions(obj, cI)
            fs = zeros(1, obj.num_mat);
            fs(1) = 1.0 - cI;
            for i = 1:obj.num_inc
                fs(i + 1) = cI * obj.xis(i);
            end
        end
        % this is the same as above for all methods (DD, MT, ...) except
        % Differential wherein this value is for inclusions only and takes
        % the value xi(i)/(1 - cI)
        function effective_fs = GetEffectiveVolumeFractions(obj, cI, isDifferential)
            if (isDifferential == 0)
                effective_fs = obj.GetAbsoluteVolumeFractions(cI);
                return;
            end
            effective_fs = zeros(1, obj.num_mat);
            effective_fs(1) = 1.0 - cI; % will not be used anyway
            cImax = min(cI, 1.0 - 1e-6);
            denomInv = 1.0 / (1.0 - cImax);
            for i = 1:obj.num_inc
                effective_fs(i + 1) = denomInv * obj.xis(i);
            end
        end
        % As and Bs are [para_sz X num_mat] matrices, col i -> material i
        % (numbering starting from matrix), row 1 -> bulk, row 2 ->
        % shear

        % para_0 (1 x para_sz) are bulk and shear properties of reference material.
        % 0 is:
        %:  DD, MT  : matrix
        %   HS      : max and min K/mu for HS +/- (or in general any 0)
        %   SC      : an ongoing homogenized K, mu that will be updated
        %   Diff    : current matrix (C*(cI))

        % mat0 is matrix says whether 0 is matrix, which obviously only
        % true for DD and MT

        % computeB: computes B too
        function [As, Bs] = ComputeConcentrations_AB(obj, para_0, mat0_isMatrix, computeB)
            As = zeros(obj.para_sz, obj.num_mat); % rows for K, mu, then HCL_likes
            As(:, 1) = 1.0;
            if (computeB)
                Bs = As;
            else
                Bs = [];
            end
            st = 2;
            s = obj.s_M;
            if (~mat0_isMatrix)
                K = para_0(1);
                mu = para_0(2);
                [s(1), s(2)] = Kmu2_s1s2(K, mu, obj.mode);
                for pos = obj.flds2Homog_HCL_st:obj.para_sz
                    p0 = para_0(pos);
                    s(pos) = f0fi_2ndOrderTen_Dilute(p0, p0, obj.mode, 0);
                end
                st = 1;
            end
            for j = st:obj.num_mat
                para_j = obj.para_all_phases{j}; 
                for beta = 1:obj.para_sz % mode: beta = 1 (bulk), 2 (shear)
                    % ratio of material i stiffness (K or mu) to
                    % corresponding value of reference material
                    r_i0_beta = para_j(beta) / para_0(beta);
                    Ai0 = 1.0 / (1.0 + s(beta) * (r_i0_beta - 1.0));
                    As(beta, j) = Ai0;
                    if (computeB)
                        Bs(beta, j) = r_i0_beta * Ai0;
                    end
                end
            end
        end

        function As = ComputeConcentrationsExact2PhaseMaterial(obj, para_star, cI)
            As = zeros(obj.para_sz, obj.num_mat);
            para_M = obj.para_all_phases{1};
            para_I = obj.para_all_phases{2};
            cM = 1.0 - cI;
            for beta = 1:obj.para_sz
                ps = para_star(beta);
                pI = para_I(beta);
                pM = para_M(beta);
                denom = pI - pM;
                tol = 1e-5 * pM;
                if (abs(denom) < tol)
                    A2 = 1.0;
                    A1 = 1.0;
                else
                    A2 = (ps - pM) / denom;
                    A1 = (1 - A2) / cM;
                    A2 = A2 / cI;
                end
                As(beta, 1) = A1; 
                As(beta, 2) = A2; 
            end
        end            
        
        % This is when there are more than 2 phases and A's cannot be
        % computed. But, using dilute approximation one can do a workaround
        % fs is the vector of volume fraction
        function [As, Bs] = ComputeNormalizedConcentrations_AB_UseA(obj, para_0, fs, computeB)
            As = ones(obj.para_sz, obj.num_mat); % rows for K, mu, then HCL_likes
            if (computeB)
                Bs = As;
            else
                Bs = [];
            end
            K = para_0(1);
            mu = para_0(2);
            [s(1), s(2)] = Kmu2_s1s2(K, mu, obj.mode);
            for pos = obj.flds2Homog_HCL_st:obj.para_sz
                p0 = para_0(pos);
                s(pos) = f0fi_2ndOrderTen_Dilute(p0, p0, obj.mode, 0);
            end
            if (computeB)
                rats = zeros(obj.para_sz, obj.num_mat);
            end
            for j = 1:obj.num_mat
                para_j = obj.para_all_phases{j}; 
                for beta = 1:obj.para_sz % mode: beta = 1 (bulk), 2 (shear)
                    % ratio of material i stiffness (K or mu) to
                    % corresponding value of reference material
                    r_i0_beta = para_j(beta) / para_0(beta);
                    Ai0 = 1.0 / (1.0 + s(beta) * (r_i0_beta - 1.0));
                    As(beta, j) = Ai0;
                    if (computeB)
                        rats(beta, j) = r_i0_beta;
                    end
                end
            end

            for beta = 1:obj.para_sz % mode: beta = 1 (bulk), 2 (shear)
                correction = 0.0;
                for j = 1:obj.num_mat
                    correction = correction + As(beta, j) * fs(j);
                end
                correction = 1.0 / correction;
                for j = 1:obj.num_mat
                    As(beta, j) = correction * As(beta, j);
                end
            end
            if (computeB)
                for beta = 1:obj.para_sz % mode: beta = 1 (bulk), 2 (shear)
                    for j = 1:obj.num_mat
                        Bs(beta, j) = rats(beta, j) * As(beta, j);
                    end
                end
            end
        end

        function [As, Bs] = ComputeNormalizedConcentrations_AB_UseB(obj, para_0, fs, computeB)
            As = ones(obj.para_sz, obj.num_mat); % rows for K, mu, then HCL_likes
            Bs = As;
            K = para_0(1);
            mu = para_0(2);
            [s(1), s(2)] = Kmu2_s1s2(K, mu, obj.mode);
            for pos = obj.flds2Homog_HCL_st:obj.para_sz
                p0 = para_0(pos);
                s(pos) = f0fi_2ndOrderTen_Dilute(p0, p0, obj.mode, 0);
            end
            if (computeB)
                rats = zeros(obj.para_sz, obj.num_mat);
            end
            for j = 1:obj.num_mat
                para_j = obj.para_all_phases{j}; 
                for beta = 1:obj.para_sz % mode: beta = 1 (bulk), 2 (shear)
                    % ratio of material i stiffness (K or mu) to
                    % corresponding value of reference material
                    r_i0_beta = para_j(beta) / para_0(beta);
                    Ai0 = 1.0 / (1.0 + s(beta) * (r_i0_beta - 1.0));
                    As(beta, j) = Ai0;
                    rats(beta, j) = r_i0_beta;
                    Bs(beta, j) = r_i0_beta * As(beta, j);
                end
            end

            for beta = 1:obj.para_sz % mode: beta = 1 (bulk), 2 (shear)
                correction = 0.0;
                for j = 1:obj.num_mat
                    correction = correction + Bs(beta, j) * fs(j);
                end
                correction = 1.0 / correction;
                for j = 1:obj.num_mat
                    Bs(beta, j) = correction * Bs(beta, j);
                end
            end
            for beta = 1:obj.para_sz % mode: beta = 1 (bulk), 2 (shear)
                for j = 1:obj.num_mat
                    As(beta, j) = Bs(beta, j) / rats(beta, j);
                end
            end
        end
        
        % cI: volume fraction of all inclusions combined

        % computeD: compute compliance (sigma based approaches, only make
        % sense for DD and MT)

        % compute_corrections: computes corrections (besides base terms
        % below) -> corrections are computed for MT and HS

        % para_0: 0 material (for Ai,0 and Bi,0 values)
        % mat0_isMatrix: says if 0 is matrix

        % para_B: is para_B, they are para_Matrix unless dealing with
        % Differential method where in these values need to be provided
        % isDifferential: say is the method is differential: In addition to above change, it also does not add CB and DB terms below

        % C_term = CB + (sum_i=2 fi(Ci - CB)Ai,0) correctionC
        % correctionC =  (sum_i=1 fi Ai,0)^-1
        %       C_term_wo_correction without correction (DD, SC, Diff)
        %       C_term_w_correction with correction (MT, HS)
        %   CB term is not added for differential

        % D_term = DB + (sum_i=2 fi(Di - DB)Bi,0) correctionB
        % correctionD =  (sum_i=1 fi Bi,0)^-1
        %       D_term_wo_correction without correction (DD, SC, Diff)
        %       D_term_w_correction with correction (MT, HS)
        %   DB term is not added for differential

        % As and Bs are w/o correction. As & Bs w correction, correct them
        % such that <A> = 1 and <B> = 1
        function [C_term_wo_correction, C_term_w_correction, D_term_wo_correction, D_term_w_correction, As, Bs, As_w_correction, Bs_w_correction, effective_fs] = Compute_C_D_terms(obj, cI, para_0, para_B, mat0_isMatrix, isDifferential, computeD, compute_corrections)
            C_term_wo_correction = zeros(1, obj.para_sz);
            C_term_w_correction = zeros(1, obj.para_sz);
            D_term_wo_correction = zeros(1, obj.para_sz);
            D_term_w_correction = zeros(1, obj.para_sz);
            if (~isDifferential)
                para_B = obj.para_all_phases{1}; % matrix properties
            end
            [As, Bs] = ComputeConcentrations_AB(obj, para_0, mat0_isMatrix, computeD);
            As_w_correction = [];
            Bs_w_correction = [];
            % compute volume fractions that are used in formulas below
            effective_fs = GetEffectiveVolumeFractions(obj, cI, isDifferential);
            for beta = 1:obj.para_sz % mode
                CB = para_B(beta);
                for j = 2:obj.num_mat
                    para_j = obj.para_all_phases{j};
                    f = effective_fs(j);
                    Aj = As(beta, j);
                    Cj_CB = para_j(beta) - CB;
                    C_term_wo_correction(beta) = C_term_wo_correction(beta) + f * Cj_CB * Aj;
                end
            end
            if (compute_corrections)
                As_w_correction = zeros(obj.para_sz, obj.num_mat);
                for beta = 1:obj.para_sz
                    correction = 0;
                    for j = 1:obj.num_mat
                        f = effective_fs(j);
                        Aj = As(beta, j);
                        correction = correction + f * Aj;
                    end
                    correction = 1.0 / correction;
                    As_w_correction(beta, :) = As(beta, :) * correction;
                    C_term_w_correction(beta) = C_term_wo_correction(beta) * correction;
                    if (~isDifferential)
                        C_term_w_correction(beta) = C_term_w_correction(beta) + para_B(beta);
                    end
                end
            end
            if (~isDifferential)
                for beta = 1:obj.para_sz
                    C_term_wo_correction(beta) = C_term_wo_correction(beta) + para_B(beta);
                end
            end

            if (computeD == 0)
                return;
            end

            para_BInv = 1.0 ./ para_B;
            for beta = 1:obj.para_sz % mode
                DB = para_BInv(beta);
                for j = 2:obj.num_mat
                    paraInv_j = 1.0 ./ obj.para_all_phases{j};
                    f = effective_fs(j);
                    Bj = Bs(beta, j);
                    Dj_DB = paraInv_j(beta) - DB;
                    D_term_wo_correction(beta) = D_term_wo_correction(beta) + f * Dj_DB * Bj;
                end
            end
            if (compute_corrections)
                Bs_w_correction = zeros(obj.para_sz, obj.num_mat);
                for beta = 1:obj.para_sz
                    correction = 0;
                    for i = 1:obj.num_mat
                        f = effective_fs(i);
                        Bj = Bs(beta, i);
                        correction = correction + f * Bj;
                    end
                    correction = 1.0 / correction;
                    Bs_w_correction(beta, :) = Bs(beta, :) * correction;
                    D_term_w_correction(beta) = D_term_wo_correction(beta) * correction;
                    if (~isDifferential)
                        D_term_w_correction(beta) = D_term_w_correction(beta) + para_BInv(beta);
                    end
                end
            end
            if (~isDifferential)
                for beta = 1:obj.para_sz
                    D_term_wo_correction(beta) = D_term_wo_correction(beta) + para_BInv(beta);
                end
            end
        end

        %%%%% calcuating different type of stiffness
        % Voigt and Reuss limits
        function [C_Reuss, C_Voigt, A_Reuss, A_Voigt] = Compute_Reuss_Voigt(obj, cI, computeAs)
            if (nargin < 3)
                computeAs = 1;
            end
            C_Reuss = zeros(1, obj.para_sz);
            C_Voigt = zeros(1, obj.para_sz);
            % compute volume fractions that are used in formulas below
            effective_fs = GetEffectiveVolumeFractions(obj, cI, 0);
            obj.num_mat = obj.num_mat;
            for beta = 1:obj.para_sz
                for i = 1:obj.num_mat
                    f = effective_fs(i);
                    C = obj.para_all_phases{i}(beta);
                    C_Reuss(beta) = C_Reuss(beta) + f / C;
                    C_Voigt(beta) = C_Voigt(beta) + f * C;
                end
                C_Reuss(beta) = 1.0 / C_Reuss(beta);
            end
            if (computeAs == 0)
                return;
            end
            A_Voigt = ones(obj.para_sz, obj.num_mat);
            A_Reuss = zeros(obj.para_sz, obj.num_mat);
            for beta = 1:obj.para_sz
                for i = 1:obj.num_mat
                    C = obj.para_all_phases{i}(beta);
                    A_Reuss(beta, i) = C_Reuss(beta) / C;
                end
            end
        end

        % Hashin-Shtrikman limits
        function [C_HS_minus, C_HS_plus, A_HS_minus, A_HS_plus] = Compute_HS_limits(obj, cI)
            para_0s = cell(2, 1);
            for mp = 1:2
                para_0s{mp} = zeros(1, obj.para_sz);
            end
            para_B = obj.para_all_phases{1};

            % finding min and max of properties
            for beta = 1:obj.para_sz
                Cs = zeros(1, obj.num_mat);
                for j = 1:obj.num_mat
                    Cs(j) = obj.para_all_phases{j}(beta);
                end
                Csm = min(Cs);
                CsM = max(Cs);
                para_0s{1}(beta) = Csm;
                para_0s{2}(beta) = CsM;
            end
            if ((obj.verbose) && (abs(cI - obj.cIVerbose) < 1e-3))
                fprintf(1, 'cI = %g\n', cI);
                para_M = obj.para_all_phases{1}
                para_I = obj.para_all_phases{2}
                fprintf(1, 'Ratios:\n');
                paraM2I = para_M ./ para_I
                fprintf(1, 'HS-(min) material properties\n');
                paraMin =  para_0s{1}
                fprintf(1, 'HS-(max) material properties\n');
                paraMax =  para_0s{2}
            end

            isDifferential = 0;
            computeD = 0;
            compute_corrections = 1;
            mat0_isMatrix = 0;
            for mp = 1:2
                para_0 = para_0s{mp};
                [C_term_wo_correction, C_term_w_correction, D_term_wo_correction, ...
                    D_term_w_correction, As, Bs, As_w_correction, Bs_w_correction] = ...
                    Compute_C_D_terms(obj, cI, para_0, para_B, mat0_isMatrix, isDifferential, ...
                    computeD, compute_corrections);
                if (mp == 1)
                    C_HS_minus = C_term_w_correction;
                    A_HS_minus = As_w_correction;
                else
                    C_HS_plus = C_term_w_correction;
                    A_HS_plus = As_w_correction;
                end
            end
        end

        % DD and Mori-Tanaka, epsilon based, sigma based
        function [C_DD_epsilon, C_DD_sigma, C_MT_epsilon, C_MT_sigma, A_DD_epsilon, A_DD_sigma, A_MT_epsilon, A_MT_sigma, effective_fs] = Compute_DD_MT(obj, cI)
            para_B = obj.para_all_phases{1};
            para_0 = para_B;
            mat0_isMatrix = 1;
            isDifferential = 0;
            computeD = 1;
            compute_corrections = 1;
   
            [C_term_wo_correction, C_term_w_correction, D_term_wo_correction, D_term_w_correction, As, Bs, As_w_correction, Bs_w_correction, effective_fs] = Compute_C_D_terms(obj, cI, para_0, para_B, mat0_isMatrix, isDifferential, computeD, compute_corrections);
            C_DD_epsilon = C_term_wo_correction;
            C_DD_sigma = 1.0 ./ D_term_wo_correction;
            C_MT_epsilon = C_term_w_correction;
            C_MT_sigma = 1.0 ./ D_term_w_correction;

            A_DD_epsilon = As;
            A_DD_sigma = As; % while this method uses B, in Compute_thermomechAfterKmumuLStar isSelfConsistent = 0 will use KMatrix rather than K* to compute B1K, ...
            A_MT_epsilon = As_w_correction;
            A_MT_sigma = As_w_correction; % note MT is self-consistent, so sigma and epsilon give the same value
        end

        % Self-Consistent (SC) with provided initial guess
        function [C_SC, A_SC, converged] = Compute_CS(obj, cI, maxNumIteration, relTol, C_SC_ini)
            if (nargin < 3)
                maxNumIteration = 200;
            end
            if (nargin < 4)
                relTol = 1e-3;
            end
            if (nargin < 5)
                C_SC_ini = [];
            end
            if (isempty(C_SC_ini))
                [C_HS_minus, C_HS_plus] = Compute_HS_limits(obj, cI);
                C_SC_ini = 0.5 * (C_HS_minus + C_HS_plus);
            end
            para_B = obj.para_all_phases{1};
            mat0_isMatrix = 0;
            isDifferential = 0;
            computeD = 0;

            compute_corrections = obj.use_corrections4SC;

            converged = 0;
            iter = 0;
            para_0 = C_SC_ini;
            while ((converged == 0) && (iter < maxNumIteration))
                % As_w_correction -> A_SC
                [para_0_new, C_term_w_correction, D_term_wo_correction, D_term_w_correction, As, Bs, A_SC, Bs_w_correction] = Compute_C_D_terms(obj, cI, para_0, para_B, mat0_isMatrix, isDifferential, computeD, compute_corrections);
                if (obj.use_corrections4SC)
                    para_0_new = C_term_w_correction;
                end
                converged = 1;
                for beta = 1:obj.para_sz
                    valNew = para_0_new(beta);
                    valOld = para_0(beta);
                    relError = abs(valNew - valOld) / max(valNew, valOld);
                    if (relError > relTol)
                        converged = 0;
                        break;
                    end
                end
                para_0 = para_0_new;
                iter = iter + 1;
            end
            C_SC = para_0_new;
            %% This part is not needed and is just included to demonstrate that for SC average of Ai and Bi is 1.
            % Comment out to show this ...
            % compute sum of fi Ai,0_dil ...
            if (0)
                computeB = 1;
                [As, Bs] = ComputeConcentrations_AB(obj, para_0_new, mat0_isMatrix, computeB);
                effective_fs = GetEffectiveVolumeFractions(obj, cI, isDifferential);
                As = ones(obj.para_sz, obj.num_mat);

                sum_fA = effective_fs(1) * As(1,:);
                sum_fB = effective_fs(1) * Bs(1,:);
                for i = 2:obj.num_mat
                    sum_fA = sum_fA + effective_fs(i) * As(i,:);
                    sum_fB = sum_fB + effective_fs(i) * Bs(i,:);
                end
                fprintf(1, '%g\t%g\t%g\t%g\t%g\n', cI, sum_fA(1), sum_fA(2), sum_fB(1), sum_fB(2));
            end
        end

        % Differential: Computes differential C at cI+delcI from it's
        % previous value at cI, using RK4 method
    
        % computeAIntegral: if there are more than 2 phases, there is no
        % way to calculate correct A's from homogenized values. It's plan
        % to only turn it on for num_inc > 1
        % A integral: integral sum_j efj (A(j,*) - I), efj = effective vf
        % of phase j = xi_j/(1-cI). This integral will be used to calculate
        % correct A values later.
        % A integral is the actual integral for A

        function [C_Diff_cI_plus_delcI, AInegral_plus_delAIntegral] = Compute_Differential_C_based_cI_plus_del_cI_Aux(obj, cI, delcI, C_Diff_cI, computeAIntegral, AInegral)
            if (nargin < 5)
                computeAIntegral = 0;
            end
            % dC/dc = f(c, C), C = stiffness, c = concentration of inclusion phase (cI) ->
            % C(c+delC) = C(c) + delc/6 * (k1 + 2k2 + 2k3 + k4)
            % k1 = f(c, C)
            % k2 = f(c + delc / 2, C + delc k1 / 2)
            % k3 = f(c + delc / 2, C + delc k2 / 2)
            % k4 = f(c + delc    , C + delc k3    )
            half_delcI = 0.5 * delcI;
            compute_corrections = 0;
            computeD = 0;
            isDifferential = 1;
            mat0_isMatrix = 0;

            delAIntegral = 0.0;

            % calculating k1
            cI2Use = cI;
            para_0B = C_Diff_cI;
            [k1, C_term_w_correction, D_term_wo_correction, D_term_w_correction, As, Bs, As_w_correction, Bs_w_correction, effective_fs] = ...
                Compute_C_D_terms(obj, cI2Use, para_0B, para_0B, mat0_isMatrix, isDifferential, computeD, compute_corrections);
            if (computeAIntegral)
                As_incs = As(obj.para_sz, 2: obj.num_mat); eff_v_incs = effective_fs(2: obj.num_mat);
                k1_AInt = As_incs * eff_v_incs';
            end

            % calculating k2
            cI2Use = cI + half_delcI;
            para_0B = C_Diff_cI + half_delcI * k1;
            [k2, C_term_w_correction, D_term_wo_correction, D_term_w_correction, As, Bs, As_w_correction, Bs_w_correction, effective_fs] = ...
                Compute_C_D_terms(obj, cI2Use, para_0B, para_0B, mat0_isMatrix, isDifferential, computeD, compute_corrections);
            if (computeAIntegral)
                As_incs = As(obj.para_sz, 2: obj.num_mat); eff_v_incs = effective_fs(2: obj.num_mat);
                k2_AInt = As_incs * eff_v_incs';
            end

            % calculating k3
            % cI2Use = cI + half_delcI; -> not changed
            para_0B = C_Diff_cI + half_delcI * k2;
            [k3, C_term_w_correction, D_term_wo_correction, D_term_w_correction, As, Bs, As_w_correction, Bs_w_correction, effective_fs] = ...
                Compute_C_D_terms(obj, cI2Use, para_0B, para_0B, mat0_isMatrix, isDifferential, computeD, compute_corrections);
            if (computeAIntegral)
                As_incs = As(obj.para_sz, 2: obj.num_mat); eff_v_incs = effective_fs(2: obj.num_mat);
                k3_AInt = As_incs * eff_v_incs';
            end

            % calculating k4
            cI2Use = cI + delcI;
            if (1.0 - cI2Use < 1e-4) % too close to 1.0 division by zero problem in 1/(1 - cI) term
                k4 = k3;
            else
                para_0B = C_Diff_cI + delcI * k3;
                [k4, C_term_w_correction, D_term_wo_correction, D_term_w_correction, As, Bs, As_w_correction, Bs_w_correction, effective_fs] = ...
                    Compute_C_D_terms(obj, cI2Use, para_0B, para_0B, mat0_isMatrix, isDifferential, computeD, compute_corrections);
            if (computeAIntegral)
                As_incs = As(obj.para_sz, 2: obj.num_mat); eff_v_incs = effective_fs(2: obj.num_mat);
                k4_AInt = As_incs * eff_v_incs';
            end
            end
            C_Diff_cI_plus_delcI = C_Diff_cI + delcI / 6.0 * (k1 + 2.0 * (k2 + k3) + k4);
            if (computeAIntegral)
                AInegral_plus_delAIntegral = AInegral +  + delcI / 6.0 * (k1_AInt + 2.0 * (k2_AInt + k3_AInt) + k4_AInt);
            else
                AInegral_plus_delAIntegral = 0.0;
            end
        end

        function D_Diff_cI_plus_delcI = Compute_Differential_D_based_cI_plus_del_cI_Aux(obj, cI, delcI, D_Diff_cI)
            % dD/dc = f(c, D), D = compliance, c = concentration of inclusion phase (cI) ->
            % D(c+delC) = D(c) + delc/6 * (k1 + 2k2 + 2k3 + k4)
            % k1 = f(c, D)
            % k2 = f(c + delc / 2, D + delc k1 / 2)
            % k3 = f(c + delc / 2, D + delc k2 / 2)
            % k4 = f(c + delc    , D + delc k3    )
            half_delcI = 0.5 * delcI;
            compute_corrections = 0;
            computeD = 1;
            isDifferential = 1;
            mat0_isMatrix = 0;

            % calculating k1
            cI2Use = cI;
            para_0B = 1.0 ./ D_Diff_cI;
            % not used outputs As, Bs, As_w_correction, Bs_w_correction, effective_fs
            [C_term_wo_correction, C_term_w_correction, k1, D_term_w_correction] = Compute_C_D_terms(obj, cI2Use, para_0B, para_0B, mat0_isMatrix, isDifferential, computeD, compute_corrections);

            % calculating k2
            cI2Use = cI + half_delcI;
            para_0B = 1.0 ./ (D_Diff_cI + half_delcI * k1);
            [C_term_wo_correction, C_term_w_correction, k2, D_term_w_correction] = Compute_C_D_terms(obj, cI2Use, para_0B, para_0B, mat0_isMatrix, isDifferential, computeD, compute_corrections);
            % calculating k3
            % cI2Use = cI + half_delcI; -> not changed
            para_0B = 1.0 ./ (D_Diff_cI + half_delcI * k2);
            [C_term_wo_correction, C_term_w_correction, k3, D_term_w_correction] = Compute_C_D_terms(obj, cI2Use, para_0B, para_0B, mat0_isMatrix, isDifferential, computeD, compute_corrections);
            % calculating k4
            cI2Use = cI + delcI;
            if (1.0 - cI2Use < 1e-4) % too close to 1.0 division by zero problem in 1/(1 - cI) term
                k4 = k3;
            else
                para_0B = 1.0 ./ (D_Diff_cI + delcI * k3);
                [C_term_wo_correction, C_term_w_correction, k4, D_term_w_correction] = Compute_C_D_terms(obj, cI2Use, para_0B, para_0B, mat0_isMatrix, isDifferential, computeD, compute_corrections);
            end
            D_Diff_cI_plus_delcI = D_Diff_cI + delcI / 6.0 * (k1 + 2.0 * (k2 + k3) + k4);
        end

        function [cIs, Cs_DiffEpsilon, As_DiffEpsilon, Cs_DiffSigma, As_DiffSigma] = Compute_Differential(obj, delcI, cIMax, compute_sigma_versionToo)
            if (nargin < 2)
                delcI = 0.005;
            end
            if (nargin < 3)
                cIMax = 1.0;
            end
            if (nargin < 4)
                compute_sigma_versionToo = 0;
            end
            if (delcI < 0)
                sz = -delcI;
                delcI = cIMax / sz;
            else
                sz = ceil(cIMax / delcI); % number of segments
                delcI = cIMax / sz;
            end
            cIs = 0:delcI:cIMax;
            sz = sz + 1; % number of points

            AsM = zeros(obj.para_sz, obj.num_mat);
            AsM(:, 1) = 1;

            Cs_DiffEpsilon = zeros(sz, obj.para_sz);
            As_DiffEpsilon = cell(1, sz);
            As_DiffEpsilon{1} = AsM;
            para_M = obj.para_all_phases{1};
            Cs_DiffEpsilon(1, :) = para_M;

            for i = 2:sz
                cI = cIs(i - 1);
                C_Diff_cI = Cs_DiffEpsilon(i - 1,:);
                C_Diff_cI_plus_delcI = Compute_Differential_C_based_cI_plus_del_cI_Aux(obj, cI, delcI, C_Diff_cI);
                Cs_DiffEpsilon(i,:) = C_Diff_cI_plus_delcI;
            end
            % computing A can be tricky!
            if (obj.num_mat == 2) % This will be exact
                for i = 2:sz
                    cI = cIs(i);
                    para_star = Cs_DiffEpsilon(i,:);
                    As = obj.ComputeConcentrationsExact2PhaseMaterial(para_star, cI);
                    As_DiffEpsilon{i} = As;
                end
            else
                % this is not exact, but can be a good work-around!
                for i = 2:sz
                    cI = cIs(i);
                    % use isDifferential 0 as the 3rd parameter below, so
                    % that it gives the true vfs
                    effective_fs = GetEffectiveVolumeFractions(obj, cI, 0);
                    para_star = Cs_DiffEpsilon(i,:);
                    As = obj.ComputeNormalizedConcentrations_AB_UseA(para_star, effective_fs, 0);
                    As_DiffEpsilon{i} = As;
                end
            end

            if (compute_sigma_versionToo == 0)
                return;
            end

            Cs_DiffSigma = zeros(sz, obj.para_sz);
            Cs_DiffSigma(1, :) = para_M;
            As_DiffSigma = cell(1, sz);
            As_DiffSigma{1} = AsM;

            for i = 2:sz
                cI = cIs(i - 1);
                C_Diff_cI = Cs_DiffSigma(i - 1,:);
                D_Diff_cI = 1.0 ./ C_Diff_cI;
                D_Diff_cI_plus_delcI = Compute_Differential_D_based_cI_plus_del_cI_Aux(obj, cI, delcI, D_Diff_cI);
                C_Diff_cI_plus_delcI = 1.0 ./ D_Diff_cI_plus_delcI;
                Cs_DiffSigma(i,:) = C_Diff_cI_plus_delcI;
            end

            if (obj.num_mat == 2) % This will be exact
                for i = 2:sz
                    cI = cIs(i);
                    para_star = Cs_DiffSigma(i,:);
                    As = obj.ComputeConcentrationsExact2PhaseMaterial(para_star, cI);
                    As_DiffSigma{i} = As;
                end
            else
                % this is not exact, but can be a good work-around!
                for i = 2:sz
                    cI = cIs(i);
                    % use isDifferential 0 as the 3rd parameter below, so
                    % that it gives the true vfs
                    effective_fs = GetEffectiveVolumeFractions(obj, cI, 0);
                    para_star = Cs_DiffEpsilon(i,:);
                    As = obj.ComputeNormalizedConcentrations_AB_UseB(para_star, effective_fs, 0);
                    As_DiffSigma{i} = As;
                end
            end
        end

        % compute all but Differential
        % Cs: [cm_max x para_sz]
        % As: cm_max, each a para_sz x num_mat matrix
        function [Cs, As, effective_fs] = Compute_All_but_Differential(obj, cI, maxNumIteration, relTol, C_SC_ini, compute_sigma_versionToo, compute_MT_sigma, cm_max)
            computeAs = 1;
            if (nargin < 3)
                maxNumIteration = 100;
            end
            if (nargin < 4)
                C_SC_ini = [];
            end
            if (nargin < 5)
                compute_sigma_versionToo = 0;
            end
            if (nargin < 6)
                compute_MT_sigma = 1;
            end
            if (nargin < 7)
                cm_max = obj.i_max;
            end

            %            K_mu_E_nu_lambds_All_but_Diff = cell(obj.i_max, 1);
            Cs = ones(cm_max, obj.para_sz) * NaN;
            As = cell(1, cm_max);

            [Cs(obj.i_Reuss, :), Cs(obj.i_Voigt, :), As{obj.i_Reuss}, As{obj.i_Voigt}] = Compute_Reuss_Voigt(obj, cI, computeAs);


            [Cs(obj.i_HS_minus, :), Cs(obj.i_HS_plus, :), As{obj.i_HS_minus}, As{obj.i_HS_plus}] = Compute_HS_limits(obj, cI);
            [Cs(obj.i_DD_epsilon, :), Cs(obj.i_DD_sigma, :), Cs(obj.i_MT_epsilon, :), CsMTSigma, ...
             As{obj.i_DD_epsilon}, As{obj.i_DD_sigma}, As{obj.i_MT_epsilon}, AsMTSigma, effective_fs] = ...
                Compute_DD_MT(obj, cI);
            if (obj.i_MT_sigma <= cm_max)
                Cs{obj.i_MT_sigma} = CsMTSigma;
                As{obj.i_MT_sigma} = AsMTSigma;
            end
            if (isempty(C_SC_ini))
                C_SC_ini = Cs(obj.i_MT_epsilon, :);
            end
            [Cs(obj.i_SC, :), As{obj.i_SC}, converged] = Compute_CS(obj, cI, maxNumIteration, relTol, C_SC_ini);
            if (converged == 0)
                fprintf(1, 'For cI = %f convergence not achieved for CS\n', cI);
                %                pause;
            end
        end

        % Cs_AllMethods{cm}(ci, pi)
        % As_AllMethods{cm}{ci}(pi, matj)
        % cI: num_cI x 1 -> only overall inclusion vfs
        % fss: [num_cI x num_mat] each phases vol frac included
        function [Cs_AllMethods, As_AllMethods, cIs, fss, cm_max] = Compute_All_Volumefractions_Part1(obj, delcI, cIMax, maxNumIteration, relTol, compute_sigma_versionToo)
            use_prev_CS_C_4_CS_ini_guess = 1;

            cm_max = obj.i_Diff_epsilon;
            if (compute_sigma_versionToo)
                cm_max = obj.i_Diff_sigma;
            end
            compute_MT_sigma = 0;

            Cs_AllMethods = cell(1, cm_max);
            As_AllMethods = cell(1, cm_max);

            if (compute_sigma_versionToo)
                [cIs, Cs_AllMethods{obj.i_Diff_epsilon}, As_AllMethods{obj.i_Diff_epsilon}, Cs_AllMethods{obj.i_Diff_sigma}, As_AllMethods{obj.i_Diff_sigma}] = ...
                    obj.Compute_Differential(delcI, cIMax, compute_sigma_versionToo);
            else
                [cIs, Cs_AllMethods{obj.i_Diff_epsilon}, As_AllMethods{obj.i_Diff_epsilon}] = ...
                    obj.Compute_Differential(delcI, cIMax, compute_sigma_versionToo);
            end
                
            num_cIs = length(cIs);
            fss = zeros(num_cIs, obj.num_mat);
            C_SC_ini = [];

            for cm = 1:obj.i_SC
                Cs_AllMethods{cm} = zeros(num_cIs, obj.para_sz);
                As_AllMethods{cm} = cell(1, num_cIs);
            end

            for ci = 1:num_cIs
                cI = cIs(ci);
                if (use_prev_CS_C_4_CS_ini_guess && (ci > 1))
                    C_SC_ini = Cs_AllMethods{obj.i_SC}(ci - 1, :);
                end
                [Cs_OtherMethods, As_OtherMethods, fs] = ...
                    Compute_All_but_Differential(obj, cI, maxNumIteration, relTol, C_SC_ini, ...
                    compute_sigma_versionToo, compute_MT_sigma, cm_max);
                    fss(ci, :) = fs;
                for cm = 1:obj.i_SC
                    Cs_AllMethods{cm}(ci, :) = Cs_OtherMethods(cm, :);
                    As_AllMethods{cm}{ci} = As_OtherMethods{cm};
                end
            end
        end

        % sz = cm_max = number of methods chosen
        % i is index over range of c
        % Cs  : [sz x para_sz]
        % As  : cell size sz of (para_sz, num_mat) matrices
        % hos : cell size sz of homogenized material (stores star)
        % pjos: cell of cell: pjos{i}{matj}, i <= sz; matj <= num_mat
        % fss  : [sz x num_mat]

        % b_star_ABab -> these values are provided
        % values_star_ABab, headerProperties_ABab,
        % headerProperties_ABab_Latex:
        % values_star_ABab{star_ab_ind}(i, QoI)
        % headerProperties_ABab{star_ab_ind}{QoI}
        % star_ab_ind = 1 -> star values
        %             = 2 ... num_mat + 1 -> material ABabs
        % QoI <= QoIsz for each of these star and facet terms
        % i is the index of runs (e.g. methods for one cI, of cI for one
        % method)
        function [hos, pjos, ...
                values_star_ABab, headerProperties_ABab, headerProperties_ABab_Latex, n_Properties_ABab] = ...
                ComputePrint_AllHomogenized_abcds(obj, Cs, As, fss, isSelfConsistents, b_print, addedName, preHeader, preValStrs, b_star_ABab)
            if nargin < 5
                isSelfConsistents = [];
            end
            if nargin < 6
                b_print = 1;
            end
            if nargin < 7
                addedName = '';
            end
            if nargin < 8
                preHeader = cell(0);
            end
            if nargin < 9
                preValStrs = cell(0);
            end
            if nargin < 10
                b_star_ABab = 0;
            end
            numAddedCol = length(preHeader);
            [sz, nmat] = size(fss);
            if (isempty(preValStrs))
                preValStrs = cell(1, sz);
            end
            if (isempty(isSelfConsistents))
                isSelfConsistents = ones(1, sz);
            end
            rootName = obj.baseName;
            if (strcmp(rootName, 'none') == 0)
                [status,msg,msgID] = mkdir(rootName);
                rootName = [rootName, '/', addedName];
            end
            if (b_print)
                fn = [rootName , '_mat_star.csv'];
                fidmo = fopen(fn, 'w');
                fids_ab = cell(1, obj.num_mat);
                for j = 1:obj.num_mat
                    fn = [rootName , '_mat_abcd_', num2str(j), '.csv'];
                    fids_ab{j} = fopen(fn, 'w');
                end
            end

            values_star_ABab = cell(0);
            headerProperties_ABab = cell(0);
            headerProperties_ABab_Latex = cell(0);
            n_Properties_ABab = [];
            nQoI_star = 0;
            nQoI_ABab = 0;
            
            A_HCLlikes = [];
            HCLlike_kappa_star = [];
            has_HCL = (obj.HCLlike_sz > 0);

            hos = cell(1, sz);
            pjos = cell(1, sz);
            vftol = 1e-4;

            if (b_star_ABab)
                values_star_ABab = cell(1, obj.num_mat + 1);
                headerProperties_ABab = cell(1, obj.num_mat + 1);
                headerProperties_ABab_Latex = cell(1, obj.num_mat + 1);
            end
            for mi = 1:sz
                preValStr = preValStrs{mi};
                ho = IsoTIso;
                pjsWorking = obj.pjs;
                fs = fss(mi, :);
                fsM = fs(1);
                A = As{mi}; % para_sz x num_mat matrix
                C = Cs(mi, :);
                AKs = A(1, :);
                K_star = C(1);
                Amus = A(2, :);
                mu_star = C(2);
                if (has_HCL)
                    A_HCLlikes = A(obj.flds2Homog_HCL_st:obj.para_sz, :);
                    HCLlike_kappa_star = C(obj.flds2Homog_HCL_st:obj.para_sz);
                end
                isSelfConsistent = isSelfConsistents(mi);
                
                cIzero = -1;
                if (1 - fsM < vftol)
                    cIzero = 1;
                elseif ((obj.num_mat == 2) && (fsM < vftol))
                    cIzero = 0;
                end
                if (cIzero < 0)
    	            [ho, pjsWorking] = ho.Compute_AllVals(obj.hasThermal_abcd, obj.pjs, fs, AKs, K_star, Amus, mu_star, ...
                        isSelfConsistent, A_HCLlikes, HCLlike_kappa_star);
                else
                    [ho, pjsWorking] = ho.Handle_cI_zero_case_Add_ABab(obj.pjs, cIzero, obj.hasThermal_abcd);
                end
                printHeader = (mi == 1);
                if (b_print)
                    vf = 1 - fs(1);
                    [values_star, values_ABab, headerProperties, header_ABab, headerProperties_Latex, header_ABab_Latex] = ho.getValuesHeader_PropertiesStar_ABab(pjsWorking, vf, printHeader);
                    genPrintHeaderValues(values_star, headerProperties, fidmo, printHeader, preValStr, preHeader, obj.delim);
                    for j = 1:obj.num_mat
                        genPrintHeaderValues(values_ABab{j}, header_ABab, fids_ab{j}, printHeader, preValStr, preHeader, obj.delim);
                    end
                    if (b_star_ABab)
                        if (printHeader) % first line set these these things
                            headerProperties_ABab{1} = headerProperties;
                            headerProperties_ABab_Latex{1} = headerProperties_Latex;
                            nQoI_star = length(headerProperties);

                            values_star_ABab{1} = zeros(sz, nQoI_star);
                            nQoI_ABab = length(header_ABab);
                            n_Properties_ABab = nQoI_ABab * ones(1, obj.num_mat + 1);
                            n_Properties_ABab(1) = nQoI_star;
                            for j = 1:obj.num_mat
                                jp1 = j + 1;
                                values_star_ABab{jp1} = zeros(sz, nQoI_ABab);
                                headerProperties_ABab{jp1} = header_ABab;
                                headerProperties_ABab_Latex{jp1} = header_ABab_Latex;
                            end
                        end
                        for k = 1:nQoI_star
                            values_star_ABab{1}(mi, k) = values_star(k);
                        end
                        for j = 1:obj.num_mat
                            jp1 = j + 1;
                            for k = 1:nQoI_ABab
                                values_star_ABab{jp1}(mi, k) = values_ABab{j}(k);
                            end
                        end
                    end
                end
                hos{mi} = ho;
                pjos{mi} = pjsWorking;
            end

            fclose(fidmo);
            for j = 1:obj.num_mat
                fclose(fids_ab{j});
            end
        end

        % sz = cm_max = number of methods chosen
        % i is index over range of c
        % Cs  : [sz x para_sz]
        % As  : cell size sz of (para_sz, num_mat) matrices
        % hos : cell size sz of homogenized material (stores star)
        % pjos: cell of cell: pjos{i}{matj}, i <= sz; matj <= num_mat
        % fss  : [sz x num_mat]
        function [hos, pjos, Cs, As, fs, cm_max] = Compute_1_Volumefraction(obj, cI, b_compute_Diff, compute_sigma_versionToo, b_print, delc)
            if (nargin < 6)
                delc = 0;
                if (nargin < 5)
                    b_print = 1;
                    if (nargin < 4)
                        compute_sigma_versionToo = 1;
                        if (nargin < 3)
                            b_compute_Diff = 0;
                            if (nargin < 2)
                                cI = obj.cIMax;
                            end
                        end
                    end
                end
            end
            if (cI < 0)
                cI = obj.cIMax;
            end
            [Cs, As, cm_max, fs] = Compute_1_Volumefraction_Part1(obj, cI, b_compute_Diff, compute_sigma_versionToo, delc);
            isSelfConsistents = ones(1, cm_max);
            isSelfConsistents(obj.i_DD_epsilon) = 0;
            isSelfConsistents(obj.i_DD_sigma) = 0;
            
            cIstr = strrep(num2str(cI), '.', 'p');
            addedName = ['cI_', cIstr];
            preHeader = {'Method'};
            preValStrs = cell(1, cm_max);
            for j = 1:cm_max
                preValStrs{j}{1} = obj.names{j};
            end
            fss = zeros(cm_max, obj.num_mat);
            for i = 1:cm_max
                fss(i, :) = fs;
            end
            [hos, pjos] = ComputePrint_AllHomogenized_abcds(obj, Cs, As, fss, isSelfConsistents, b_print, addedName, preHeader, preValStrs);
        end    
        % 
        function [Cs, As, cm_max, fs] = Compute_1_Volumefraction_Part1(obj, cI, b_compute_Diff, compute_sigma_versionToo, delc)
            if (nargin < 5)
                delc = 0;
                if (nargin < 4)
                    compute_sigma_versionToo = 1;
                    if (nargin < 3)
                        b_compute_Diff = 0;
                        if (nargin < 2)
                            cI = obj.cIMax;
                        end
                    end
                end
            end
            if (cI < 0)
                cI = obj.cIMax;
            end
            if (delc == 0)
                delc = obj.delcI;
            end
            compute_MT_sigma = 0;
            cm_max = obj.i_SC;
            if (b_compute_Diff)
                if (compute_sigma_versionToo)
                    cm_max = obj.i_Diff_sigma;
                else
                    cm_max = obj.i_Diff_epsilon;
                end
            end
            Cs = zeros(cm_max, obj.para_sz);
            C_SC_ini = [];
            [Cs, As, fs] = Compute_All_but_Differential(obj, cI, obj.maxNumIteration, obj.relTol, C_SC_ini, compute_sigma_versionToo, compute_MT_sigma, cm_max);

            if (b_compute_Diff)
                [cIs, Cs_DiffEpsilon, As_DiffEpsilon, Cs_DiffSigma, As_DiffSigma] = Compute_Differential(obj, delc, cI, compute_sigma_versionToo);
                sz = length(cIs);
                Cs(obj.i_Diff_epsilon, :) = Cs_DiffEpsilon(sz, :);
                As{obj.i_Diff_epsilon} = As_DiffEpsilon{sz};
                if (compute_sigma_versionToo)
                    Cs(obj.i_Diff_sigma, :) = Cs_DiffSigma(sz, :);
                    As{obj.i_Diff_sigma} = As_DiffSigma{sz};
                end
            end
        end

        %%% 
        % sz = num_cIs = number of volume fractions spanned
        % ci index over range of cI < sz
        % cm index over method name <= cm_max
        % matj index over materials <= num_max
        % pi index over parameters (K, mu, ...), pi <= para_sz
        % Cs  : {cm}(ci, pi)
        % As  : {cm}{ci}(pi, matj)
        % hos : {cm}{ci} :homogenized material (stores star)
        % pjos: cell of cell: pjos{cm}{ci}{matj}
        % fss  : (ci, matj)
        function [hos_cm_ci, pjos_cm_ci_matj, Cs_cm_ci, As_cm_ci, cIs, fss, num_cIs, cm_max] = ...
                Compute_All_Volumefractions(obj, b_plot, delcI, cIMax, maxNumIteration, relTol, compute_sigma_versionToo, b_print)

            if (nargin < 2)
                b_plot = 1;
            end
            if ((nargin < 4) || (cIMax < 0))
                cIMax = obj.cIMax;
            end
            delcI = obj.delcI;
            if ((nargin < 3) && (delcI <= 0))
                delcI = 0.01 * cIMax;
            end
            if ((nargin < 5) || (maxNumIteration < 0))
                maxNumIteration = 100;
            end
            if ((nargin < 6) || (relTol < 0))
                relTol = obj.relTol;
            end
            if (nargin < 7)
                compute_sigma_versionToo = 0;
            end
            if (nargin < 8)
                b_print = 1;
            end
            if (b_plot)
                b_print = 1;
            end
            [Cs_cm_ci, As_cm_ci, cIs, fss, cm_max] = ...
                Compute_All_Volumefractions_Part1(obj, delcI, cIMax, maxNumIteration, relTol, compute_sigma_versionToo);

            num_cIs = length(cIs);
            cI_Last = cIs(num_cIs);
            hos_cm_ci = cell(1, cm_max);
            pjos_cm_ci_matj = cell(1, cm_max);
            for cm = 1:cm_max
                hos_cm_ci{cm} = cell(1, num_cIs);
                pjos_cm_ci_matj{cm} = cell(1, num_cIs);
            end
            b_star_ABab = b_plot;

            % in this case the index will be on cI which is already being
            % printed
            preHeader = cell(0);
            preValStrs = cell(0);

            addedName = cell(1, cm_max);

            for cm = 1:cm_max
                addedName{cm} = ['method_', num2str(cm), '_', obj.names{cm}];
                Cs = Cs_cm_ci{cm};
                As = As_cm_ci{cm};
                if ((cm ~= obj.i_DD_epsilon) && (cm ~= obj.i_DD_sigma))
                    isSelfConsistents = ones(1, num_cIs);
                else
                    isSelfConsistents = zeros(1, num_cIs);
                end
                [hos_cm_ci{cm}, pjos_cm_ci_matj{cm}, ...
                    values_star_ABab{cm}, headerProperties_ABab, headerProperties_ABab_Latex, n_Properties_ABab]... 
                    = ComputePrint_AllHomogenized_abcds(obj, Cs, As, fss, isSelfConsistents, b_print, addedName{cm}, preHeader, preValStrs, b_star_ABab);
            end
            % now printing the very last cI
            if (b_print)
                CsLastcI = zeros(cm_max, obj.para_sz);
                AsLastcI = cell(1, cm_max);
                cIstr = strrep(num2str(cI_Last), '.', 'p');
                addedName = ['cI_Last_', cIstr];
                preHeader = {'Method'};
                preValStrs = cell(1, cm_max);
                for j = 1:cm_max
                    preValStrs{j}{1} = obj.names{j};
                    CsLastcI(j, :) = Cs_cm_ci{j}(num_cIs, :);
                    AsLastcI{j} = As_cm_ci{j}{num_cIs};
                end
                isSelfConsistents = ones(1, cm_max);
                isSelfConsistents(obj.i_DD_epsilon) = 0;
                isSelfConsistents(obj.i_DD_sigma) = 0;
                
                fss_method = zeros(cm_max, obj.num_mat);
                fs = fss(num_cIs, :);
                for i = 1:cm_max
                    fss_method(i, :) = fs;
                end
                [hosLastcI, pjosLastcI] = ComputePrint_AllHomogenized_abcds(obj, CsLastcI, AsLastcI, fss_method, isSelfConsistents, b_print, addedName, preHeader, preValStrs);
            end
        
            % plotting
            if (b_plot)
                rootName = obj.baseName;
                if (strcmp(rootName, 'none') == 0)
                    [status,msg,msgID] = mkdir(rootName);
                    rootName = [rootName, '/plot_'];
                end
                
                labsz = 22;
                legsz = 14;
                lineStyles = cell(1, cm_max);
                lineColors = cell(1, cm_max);
                lws = 2 * ones(1, cm_max);
                for cm = 1:cm_max
                    lineStyles{cm} = '-';
                    lineColors{cm} = [0 0 0]; % black
                end
    
                dark_gray = [0.5	0.5	0.5];
                blue = [0	0	1];
                red = [1	0	0];
                teal = [0	1	1];
                dark_blue = [0	0	0.5];
                orange = [1	102/255	0];
                green = [0 135/255 0];
                yellow = [1	1	0];
                purple = [0.5	0	1];
                brown = [0.5	0.25	0];

                ls_sigma = '--';
                
                % dark_gray, blue, red, teal, dark_blue, orange, green, yellow, purple, brown
    
                leg_i = 0;
                leg = cell(0);
                for ci = 1:obj.i_max
                    if (obj.plot_flags(ci) == 1)
                        leg_i = leg_i + 1;
                        leg{leg_i} = obj.namesLatex{ci};
                    end
                end

                lws(obj.i_Reuss) = 3;
                lws(obj.i_Voigt) = 3;
                lineStyles{obj.i_Reuss} = ls_sigma;
                lineStyles{obj.i_HS_minus} = ls_sigma;
                lineColors{obj.i_HS_minus} = dark_gray;
                lineColors{obj.i_HS_plus} = dark_gray;
                lws(obj.i_HS_minus) = 3;
                lws(obj.i_HS_plus) = 3;
    
                lineStyles{obj.i_DD_sigma} = ls_sigma;
                lineColors{obj.i_DD_epsilon} = blue;
                lineColors{obj.i_DD_sigma} = blue;
    
                lineStyles{obj.i_MT_epsilon} = ':';
                lineColors{obj.i_MT_epsilon} = red;
                lws(obj.i_MT_epsilon) = 1.5;
    
                lineColors{obj.i_SC} = green;
    
                lineColors{obj.i_Diff_epsilon} = brown;

                lineStyles{obj.i_Diff_sigma} = ls_sigma;
                lineColors{obj.i_Diff_sigma} = brown;

                lineStyles{obj.i_MT_sigma} = '-.';
                lineColors{obj.i_MT_sigma} = red;

                
                cIs_ab = cIs;
                indKeep_4Mat = [];
                if (obj.plot_mat_abs_skip_cI01 == 1)
                    if (obj.num_mat == 2)
                        indKeep_4Mat = find((cIs > 0) & (cIs < 1));
                    else
                        indKeep_4Mat = find(cIs > 0);
                    end
                    cIs_ab = cIs_ab(indKeep_4Mat);
                end

                numMatp1 = obj.num_mat + 1;
                for star_ab_ind = 1:numMatp1
                    cIs2Use = cIs;
                    nFld = n_Properties_ABab(star_ab_ind);
                    matj = star_ab_ind - 1;
                    pre_star_ab_name = 'star';
                    if (matj > 0)
                        pre_star_ab_name = ['mat_', num2str(matj)];
                        cIs2Use = cIs_ab;
                    end
                    headers = headerProperties_ABab{star_ab_ind};
                    headers_Latex = headerProperties_ABab_Latex{star_ab_ind};

                    for fii = 1:nFld
                        fn = headers{fii};
                        if ((strcmp(fn, 'vf') == 1) || (strcmp(fn, 'cI') == 1))
                            continue;
                        end
                        fnLatex = headers_Latex{fii};
                        if (obj.closeFigs)
                            figNo = 1;
                        else
                            figNo = (star_ab_ind - 1) * 100 + fii;
                        end
                        h = figure(figNo);

                        ym = inf;
                        yM = -inf;
                        
                        for cm = 1:cm_max
                            if (obj.plot_flags(cm) == 0)
                                continue;
                            end
                            y = values_star_ABab{cm}{star_ab_ind}(:, fii);
                            lw = lws(cm);
                            ls = lineStyles{cm};
                            lc = lineColors{cm};
                            if (ls == ':')
                                lw = 1.5;
                            end

                            if ((matj > 0) && (obj.plot_mat_abs_skip_cI01 == 1))
                                y = y(indKeep_4Mat);
                            end

                            plot(cIs2Use, y, 'LineWidth', lw, 'Color', lc, 'LineStyle', ls);
                            hold on;
                            if (obj.plot_limymyM)
                                ym = min(min(y), ym);
                                yM = max(max(y), yM);
                            end
                        end
        
                        xh = get(gca, 'XLabel');
                        set(xh, 'String', '$$ c_I $$', 'FontSize', labsz, 'VerticalAlignment','Top', 'Interpreter', 'latex');
                        yh = get(gca, 'YLabel');
                        set(yh, 'String', ['$$ ', fnLatex,' $$'], 'FontSize', labsz, 'VerticalAlignment','Bottom', 'Interpreter', 'latex');
                        legend(leg, 'FontSize', legsz, 'Interpreter', 'latex', 'Location', 'best');
                        legend('boxoff');
                        if ((obj.plot_limymyM) && (strcmp(fn, 'nu') == 0))
                            if ((yM/ym - 1.0) > 0.01)
                                yle = get(gca, 'ylim');
                                dely = yM - ym;
                                tol = 0.01;
                                ym = max(ym - tol * dely, yle(1));
                                yM = min(yM  + tol * dely, yle(2));
                                ylim([ym, yM]);
                            end
                        end
                        fnBase = [rootName, pre_star_ab_name];
                        
                        fnBase = [rootName, pre_star_ab_name, '_yNo_', num2str(fii), '_', fn];
                        fne = [fnBase, '.png'];
                        print('-dpng', fne);
                        fne = [fnBase, '.fig'];
                        savefig(fne);
                          if (obj.closeFigs)
                            close(h);
                          end
                    end
                end
            end
        end
    end
end
