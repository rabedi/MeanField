classdef IsoTIso
    properties
        delim = ','; % for csv file
        dbgPrint = 0;
        relTol = 1e-5;
        % mode 3: 3D
        % mode 21: plane strain
        % mode 22: plane stress
        mode = 21;
        dim = 2;
        pstn_TI = 0; 
        % pstn_TI = 1           input property is TI
        % pstn_TI = 0           input property is I        

        % isotropic and transverse isotropic properties
        % 3D or transverse properties
        K_mu_E_nu_lambdaC12_C11_K3D = zeros(1, 7);
        Dnormal = []; % normal part of compliance
        
        % 2D (PSTN): Longitudinal properties
        % n = C33, l = C31, EL = Longitudinal stiffness, nuL = Longitudinal
        % nu (sigma_z != 0), nuL = -eps_x / eps_z
        % muL = anito-plane shear module
        % sig = C eps + l epsz [1 1 0]^T
        % sig_z = l [1 1 0] eps + n epsz
        % l = cz
        
        % inverse relation
        % eps = D sig + dz epsz [1 1 0]^T
        % dz = - nuL, that's why the last entry is named such
        muL_cLzn_czl_EL_nuL_dzmnuL = [];


        % sigz = sigxpy2z * (sig_x + sig_y) + nSig * epsz + csigL * delT
        % sigz = nuL * (sig_x + sig_y) + EL * epsz + (-EL * dL3D) * delT
        % since the values are known this vector is not even calculated!
        % PSTN: last entry only nonzero with heat model
        sigxpy2z_nSig_csigL = [];
        b_sigxpy2z_nSig_csigL = 0;



        % thermal properties
        c_d_d3D = []; % d3D: real CTE (transrverse or iso), c: -Cd, d for longitudinal problem, this is the transverse component, where epsilon_z is treated as T
        cL_d3DL = []; % for PSTN, these are longitudinl components

        %%%%%%%%%%%%%%% PHASE Properties
        %%% these values are computed for the homogenized material 
        % concentrations
        A_K_mu_muL;
        B_K_mu_muL;

        % z refers to eps_z value
        % 3D or transverse
        % epsj = Aj eps + aj delT + azj epsz
        % sigj = Bj sig + bj delT + bzj epsz

        % longitudinal
        % sigLj = BLzj [1 1 0] sig + bLj delT + bLzj epsz
        a_b_bL;
        az_bz_bLz_BLz;


        % End of thermomechanics ^ (abcdCD)

        % HCL: heat conduction like: Any property that has a 2nd order
        % "stiffness" tensor, like heat conduction, EM, ...

        % 1. Transevere or 3D (with circular or spherical inclusions) is
        % homogenized with constant Eshelby value MFM
        % 2. Longitudinal direction is a simple Voigt average

        HCL_num = 0;
        HCL_kappa = []; % vector of in-plane conductivity
        HCL_kappaL = []; % if a transverse isotropy problem, we can have a different kappa in z direction

        % A and B of HCL properties for transverse (2D) and 3D
        HCL_A = [];
        HCL_B = [];
        % A and B Longitudinal
        HCL_AL = [];
        HCL_BL = [];
    end
    methods

        % cIzero = -1: not the matrix nor the inclusion
        % for volume fraction 0 or 1 (-> 2 phase material)
        % this function is only called when cI (inclusion concentration) is
        % zero (cIzero == 1) or 1 (cIzero == 0) and in the latter case size
        % of pjs must be 2. 
        % It's a trivial case that the homogenized material (in: h out
        % hout) is equal to matrix (cIzero == 1) or inclusion (cIzero, 2
        % mat)
        function [hout, pjOutWith_abcd] = Handle_cI_zero_case_Add_ABab(h, pjs, cIzero, hasThermal_abcd)
            matIndex = 1;
            if (cIzero == 0)
                matIndex = 2;
            end
            md = pjs{matIndex}.mode;
            bpstn = (md == 21);
            hout = pjs{matIndex};
            sz = length(pjs);
            pjOutWith_abcd = cell(1, sz);
            for j = 1:sz
                pjTmp = pjs{j};
                abVals = NaN;
                if (j == matIndex)
                    abVals = 1.0;
                end
                sz = 3;
                if (~bpstn)
                    sz = 2;
                end
                pjTmp.A_K_mu_muL = abVals * ones(1, sz);
                pjTmp.B_K_mu_muL = abVals * ones(1, sz);
                if (hasThermal_abcd)
                    pjTmp.a_b_bL = abVals * ones(1, sz);
                end
                if (bpstn)
                   pjTmp.az_bz_bLz_BLz = abVals * ones(1, 4);
                end
                if (pjTmp.HCL_num > 0)
                    sz = pjTmp.HCL_num;
                    AB = abVals * ones(1, sz);
                   pjTmp.HCL_A = AB;
                   pjTmp.HCL_B = AB;
                    if (bpstn)
                       pjTmp.HCL_AL = AB;
                       pjTmp.HCL_BL = AB;
                    end
                end
                pjOutWith_abcd{j} = pjTmp;
            end
        end

        % labels: cell of 
        % eg is the distinguishing para -> transverse or 3D property
        % gen OR (egEnu, egTKmu, egLambdamu, egC11mu) - input_type is the old
        % way of reading these and is obsolete now
        %   1: E and nu provided
        %   2: K and mu provided
        
        % Longitudinal ones
        % elastic
        % eLnl: reads n = C33 and l = C13 in order
        % eLEnu reads EL and nuL in order
        % eLmu: reads muL

        % thermal
        % thd3D: 3D thermal CTE
        % thd3DL: 3D thermal CTE in longitudinal direction
        % fullInitiation: initializes some larger members such as Dnormal

        % is Longitudinal ones are not provided for PSTN, the phase is
        % treated as isotropic
        function [objout, values, header, headerLatex] = Initialize(obj, labels, numbers, mode, hasThermal_abcd, fullInitiation, fidmi, matj, input_type)
            
            if (nargin < 7)
                fidmi = -1;
            end
            if (nargin < 8)
                matj = 1;
            end
            if (nargin < 9)
                input_type = 1;
            end
            objout = obj;
            pstn = (mode == 21);
            objout.mode = mode;
            objout.dim = 2;
            if (objout.mode == 3)
                objout.dim = 3;
            end
            dim = objout.dim;
            objout.pstn_TI = 0;
            % for the thermal problem
            cL = 0.0;
            d = 0.0;
            l = 0.0;
            n = 0.0;
            headerLatex = cell(0);
            szLabels = length(labels);

            % in-plane properties
            t3D_EnuRead = 0;
            for lni = 1:szLabels
                lbl = labels{lni};
                if (strcmp(lbl, 'gen'))
                    if (input_type == 1)
                        lbl = 'egTEnu';
                    elseif (input_type == 2)
                        lbl = 'egTKmu';
                    end
                end
                if (strncmp(lbl, 'eg', 2) == 0)
                    continue;
                end
                eT_lbl = lbl(3:end);

                vls = numbers{lni};
                if (strcmp(eT_lbl, 'Enu') == 1)
                    E = vls(1);
                    nu = vls(2);
                    t3D_EnuRead = 1;
                    [K, mu, lambda_C12] = Enu2_Kmulambda(E, nu, mode);
                    C11 = lambda_C12 + 2 * mu;
                else
                    if (strcmp(eT_lbl, 'Kmu') == 1)
                        K = vls(1);
                        mu = vls(2);
                    elseif (strcmp(eT_lbl, 'Lambdamu') == 1)
                        lambda_C12 = vls(1);
                        mu = vls(2);
                        if (dim ~= 3)
                            K = lambda_C12 + mu;
                        else
                            K = lamba + 2.0 / 3.0 * mu;
                        end
                    elseif (strcmp(eT_lbl, 'C11mu') == 1)
                        C11 = vls(1);
                        mu = vls(2);
                        if (dim ~= 3)
                            K = C11 - mu;
                        else
                            K = C11 - 4.0 / 3.0 * mu;
                        end
                    else
                        fprintf(1, '%s not a valid label\n', lbl);
                        pause;
                    end
                    [E, nu, lambda_C12, C11] = Kmu2_Enulambda(K, mu, mode);
                end
                objout.K_mu_E_nu_lambdaC12_C11_K3D(1) = K;
                objout.K_mu_E_nu_lambdaC12_C11_K3D(2) = mu;
                if (~pstn)
                    objout.K_mu_E_nu_lambdaC12_C11_K3D(3) = E;
                    objout.K_mu_E_nu_lambdaC12_C11_K3D(4) = nu;
                    objout.K_mu_E_nu_lambdaC12_C11_K3D(5) = lambda_C12;
                    objout.K_mu_E_nu_lambdaC12_C11_K3D(6) = C11;
                    objout.K_mu_E_nu_lambdaC12_C11_K3D(7) = K;

                    if (fullInitiation)
                        Einv = 1.0 / E;
                        nuEinv = -nu * Einv;
                        Dnormal = nuEinv * ones(dim, dim);
                        for i = 1:dim
                            Dnormal(i, i) = Einv;
                        end
                        objout.Dnormal = Dnormal;
                    end
                end
            end

            pstn_ELnuLRead = 0;
            pstn_nlRead = 0;
            muLRead = 0;
            EL = 0.0; nuL = 0.0; n = 0.0; l = 0.0;
            if (pstn)
                for lni = 1:szLabels
                    lbl = labels{lni};
                    if (strncmp(lbl, 'eL', 2) == 0)
                        continue;
                    end
                    eL_lbl = lbl(3:end);
                    vls = numbers{lni};
                    if (strcmp(eL_lbl, 'Enu') == 1)
                        EL = vls(1);
                        nuL = vls(2);
                        pstn_ELnuLRead = 1;
                        objout.pstn_TI = 1;
                    elseif (strcmp(eL_lbl, 'nl') == 1)
                        n = vls(1);
                        l = vls(2);
                        pstn_nlRead = 1;
                        objout.pstn_TI = 1;
                    elseif (strcmp(eL_lbl, 'mu') == 1)
                        muL = vls(1);
                        muLRead = 1;
                        objout.pstn_TI = 1;
                    end
                end
                if ((pstn_ELnuLRead == 0) && (pstn_nlRead == 0)) % nothing is read, the material is isotropic
                    if (t3D_EnuRead == 1) % in-plane E and nu read
                        pstn_ELnuLRead = 1;
                        EL = E;
                        nuL = nu;
                    else
                        pstn_nlRead = 1;
                        n = C11;
                        l = lambda_C12;
                    end
                end
                if (pstn_nlRead == 1) % all stiffness values are read
                    if (t3D_EnuRead == 1)
                        fprintf(1, 'Longitudinal option is nl, transverse is E and nu, but these are transverse E and nu and may confused with true 3D E and nu. Do not mix options. Use E, nu for T and L or stiffnesses for E and nu.');
                        pause;
                    end
                   [E, nu, EL, nuL, lambda_C12, K3D, C11, Dnormal, Cnormal] = TI_K_mu_n_l_to_E_nu_EL_nuL(K, mu, n, l);
                    if (fullInitiation)
                        objout.Dnormal = Dnormal;
                    end
                else % 
                    if (t3D_EnuRead == 0)
                        fprintf(1, 'Longitudinal option is EL, nuL, transverse is stiffness (K, mu). Do not mix options. Use E, nu for T and L or stiffnesses for E and nu.');
                        pause;
                    end
                    [K, mu, n, l, lambda_C12, K3D, C11, Dnormal, Cnormal] = TI_E_nu_EL_nuL_to_K_mu_n_l(E, nu, EL, nuL);
                    objout.K_mu_E_nu_lambdaC12_C11_K3D(1) = K;
                    objout.K_mu_E_nu_lambdaC12_C11_K3D(2) = mu;
                end
                objout.K_mu_E_nu_lambdaC12_C11_K3D(3) = E;
                objout.K_mu_E_nu_lambdaC12_C11_K3D(4) = nu;
                objout.K_mu_E_nu_lambdaC12_C11_K3D(5) = lambda_C12;
                objout.K_mu_E_nu_lambdaC12_C11_K3D(6) = C11;
                objout.K_mu_E_nu_lambdaC12_C11_K3D(7) = K3D;
                if (fullInitiation)
                    objout.Dnormal = Dnormal;
                end

                if (muLRead == 0)
                    muL = mu;
                end
                objout.muL_cLzn_czl_EL_nuL_dzmnuL(1) = muL;
                objout.muL_cLzn_czl_EL_nuL_dzmnuL(2) = n;
                objout.muL_cLzn_czl_EL_nuL_dzmnuL(3) = l;
                objout.muL_cLzn_czl_EL_nuL_dzmnuL(4) = EL;
                objout.muL_cLzn_czl_EL_nuL_dzmnuL(5) = nuL;
                dz = -l / dim / K;
                objout.muL_cLzn_czl_EL_nuL_dzmnuL(6) =  dz;%-nuL;

                if (objout.b_sigxpy2z_nSig_csigL)
                    if (~hasThermal_abcd)
                        [sigxpy2z, nSig, csigL] = TI_K_n_l_dz_cL_d_2_sigxpy2z_nSig_csigL(K, n, l, dz, hasThermal_abcd, cL, d);
                        objout.sigxpy2z_nSig_csigL = zeros(1, 2);
                        objout.sigxpy2z_nSig_csigL(1) = sigxpy2z;
                        objout.sigxpy2z_nSig_csigL(2) = nSig;
                        %objout.sigxpy2z_nSig_csigL(3) = csigL;
                    end
                end
            end

            if (hasThermal_abcd)
                d3D = 0.0;
                d3DL = 0.0;
                d3DLRead = 0;
                for lni = 1:szLabels
                    lbl = labels{lni};
                    if (strncmp(lbl, 'th', 2) == 0)
                        continue;
                    end
                    th_lbl = lbl(3:end);
                    vls = numbers{lni};
                    if (strcmp(th_lbl, 'd3D') == 1)
                        d3D = vls(1);
                    elseif (strcmp(th_lbl, 'd3DL') == 1)
                        d3DL = vls(1);
                        d3DLRead = 1;
                        if (pstn)
                           objout.pstn_TI = 1;
                        end
                    end
                end
                if (~d3DLRead)
                    d3DL = d3D;
                end
                [c, cL, d] = d3D_to_cds(d3D, K, mode, d3DL, l, n);

                objout.c_d_d3D = zeros(1, 3);
                objout.c_d_d3D(1) = c;
                objout.c_d_d3D(2) = d;
                objout.c_d_d3D(3) = d3D;
                
                if (pstn)
                    objout.cL_d3DL = zeros(1, 2);
                    objout.cL_d3DL(1) = cL;
                    objout.cL_d3DL(2) = d3DL;
                    
                    if (objout.b_sigxpy2z_nSig_csigL)
                        [sigxpy2z, nSig, csigL] = TI_K_n_l_dz_cL_d_2_sigxpy2z_nSig_csigL(K, n, l, dz, hasThermal_abcd, cL, d);
                        objout.sigxpy2z_nSig_csigL = zeros(1, 3);
                        objout.sigxpy2z_nSig_csigL(1) = sigxpy2z;
                        objout.sigxpy2z_nSig_csigL(2) = nSig;
                        objout.sigxpy2z_nSig_csigL(3) = csigL;
                    end
                end
            end

            % HCL properties
            objout.HCL_kappa = [];
            objout.HCL_kappaL = [];
            for lni = 1:szLabels
                lbl = labels{lni};
                if (strncmp(lbl, 'HCL', 3) == 0)
                    continue;
                end
                hcl_lbl = lbl(5:end);
                vls = numbers{lni};
                if (strcmp(hcl_lbl, 'kappa') == 1)
                    objout.HCL_kappa = vls;
                elseif (strcmp(hcl_lbl, 'kappaL') == 1)
                    objout.HCL_kappaL = vls;
                end
            end
            objout.HCL_num = length(objout.HCL_kappa);
            if (pstn)
                if (length(objout.HCL_kappaL) ~= length(objout.HCL_kappa))
                    objout.HCL_kappaL = objout.HCL_kappa;
                end
            end

            header = cell(0);
            values = [];
            if (fidmi > 0) % cannot write it
                delim = obj.delim;
                if (matj == 1)
                    [header, sz, headerLatex] = objout.getHeader_Properties();
                    fprintf(fidmi, 'mati');
                    for i = 1:sz
                        fprintf(fidmi, '%s%s', delim, header{i});
                    end
                    fprintf(fidmi, '\n');
                end
                    [values, sz] = objout.getValues_Properties();
                    fprintf(fidmi, '%d', matj);
                    for i = 1:sz
                        fprintf(fidmi, '%s%g', delim, values(i));
                    end
                    fprintf(fidmi, '\n');
            end
        end

        function Kmu = get_Kmu(obj)
            Kmu(1) = obj.K_mu_E_nu_lambdaC12_C11_K3D(1);
            Kmu(2) = obj.K_mu_E_nu_lambdaC12_C11_K3D(2);
        end
        % for s calculation
        function [para, para_sz] = get_Para_vals_4s(obj)
            [HCLlike_vals, HCLlike_sz] = obj.get_HCLlike_vals();
            para_sz = HCLlike_sz + 2;
            para = zeros(1, para_sz);
            para(1) = obj.K_mu_E_nu_lambdaC12_C11_K3D(1);
            para(2) = obj.K_mu_E_nu_lambdaC12_C11_K3D(2);
            para(3:para_sz) = HCLlike_vals;
        end
        function [HCLlike_vals, HCLlike_sz] = get_HCLlike_vals(obj)
            HCLlike_sz = obj.HCL_num;
            HCLlike_vals = obj.HCL_kappa;
            if (obj.mode == 21) % plane strain -> 2D extruded
                HCLlike_sz = HCLlike_sz + 1;
                HCLlike_vals(HCLlike_sz) = obj.muL_cLzn_czl_EL_nuL_dzmnuL(1);
            end
        end

        % h: is the homogenized field
        % pfs: are phases
        function [ho, pjos] = Compute_AllVals(h, hasThermal_abcd, pjs, fs, AKs, K_star, Amus, mu_star, isSelfConsistent, ...
            A_HCLlikes, HCLlike_kappa_star)

            num_mat = length(fs);
            AmuLs = [];
            muL_star = 0;
            mode = pjs{1}.mode;
            dim = 2;
            pstn = (mode == 21);

            HCLlike_sz = length(HCLlike_kappa_star);
            if (pstn)
                muL_star = HCLlike_kappa_star(HCLlike_sz);
                AmuLs = zeros(1, num_mat);
                for j = 1:num_mat
                    AmuLs(j) = A_HCLlikes(HCLlike_sz, j);
                end
                HCLlike_sz = HCLlike_sz - 1;
                HCLlike_kappa_star = HCLlike_kappa_star(1:HCLlike_sz);
                A_HCLlikes = A_HCLlikes(1:HCLlike_sz, :);
            end
            [ho, pjos] = h.Compute_thermomechAfterKmumuLStar(hasThermal_abcd, pjs, fs, AKs, K_star, Amus, mu_star, AmuLs, muL_star, isSelfConsistent);
            if (HCLlike_sz > 0)
                [ho, pjos] = ho.Compute_HCL_After_HCL_star(pjos, fs, A_HCLlikes, HCLlike_kappa_star, isSelfConsistent);
            end
        end

        function [header, sz, headerLatex] = getHeader_Properties(obj)
            hasThermal_abcd = ~isempty(obj.c_d_d3D);
            hasTA = (obj.mode == 21);
            cntr = 1;
            %K_mu_E_nu_lambdaC12_C11_K3D
            header{cntr} = 'K'; headerLatex{cntr} = 'K'; cntr = cntr + 1;
            header{cntr} = 'mu'; headerLatex{cntr} = '\mu'; cntr = cntr + 1;
            header{cntr} = 'E'; headerLatex{cntr} = 'E'; cntr = cntr + 1;
            header{cntr} = 'nu'; headerLatex{cntr} = '\nu'; cntr = cntr + 1;
            header{cntr} = 'lambdaC12'; headerLatex{cntr} = '\hat{\lambda}'; cntr = cntr + 1;
            header{cntr} = 'C11'; headerLatex{cntr} = 'M'; cntr = cntr + 1;
            header{cntr} = 'K3D'; headerLatex{cntr} = 'K^{3D}'; cntr = cntr + 1;
            [m, n] = size(obj.Dnormal);
            for i = 1:m
                is = num2str(i);
                for j = i:n
                    js = num2str(j);
                    header{cntr} = ['D', is, js]; headerLatex{cntr} = ['D_{', is, js, '}'];  cntr = cntr + 1;
                end
            end
            if (hasTA)
                % muL_cLzn_czl_EL_nuL_dzmnuL
                header{cntr} = 'muL'; headerLatex{cntr} = '\mu_L'; cntr = cntr + 1;
                header{cntr} = 'cLLn'; headerLatex{cntr} = 'n'; cntr = cntr + 1;
                header{cntr} = 'cTLl'; headerLatex{cntr} = 'l'; cntr = cntr + 1;
                header{cntr} = 'EL'; headerLatex{cntr} = 'E_L'; cntr = cntr + 1;
                header{cntr} = 'nuL'; headerLatex{cntr} = '\nu_L'; cntr = cntr + 1;
                header{cntr} = 'dTLmnuL'; headerLatex{cntr} = 'd_{TL}'; cntr = cntr + 1;
            end

            if (hasThermal_abcd)
                % c_d_d3D
                header{cntr} = 'cTt'; headerLatex{cntr} = 'c_{Tt}'; cntr = cntr + 1;
                header{cntr} = 'dTt'; headerLatex{cntr} = 'd_{Tt}'; cntr = cntr + 1;
                header{cntr} = 'd3D'; headerLatex{cntr} = 'd^{3D}'; cntr = cntr + 1;
                if (hasTA)
                    % cL_d3DL
                    header{cntr} = 'cLt'; headerLatex{cntr} = 'c_{Lt}'; cntr = cntr + 1;
                    header{cntr} = 'd3DL'; headerLatex{cntr} = 'd_L^{3D}'; cntr = cntr + 1;
                end
            end
            
            for HCL_i = 1:obj.HCL_num
                % HCL_kappa
                si = num2str(HCL_i);
                header{cntr} = ['kappa', si]; headerLatex{cntr} = ['\kappa_{', si, '}']; cntr = cntr + 1;
            end
            if (hasTA)
               % HCL_kappaL
               for HCL_i = 1:obj.HCL_num
                    si = num2str(HCL_i);
                    header{cntr} = ['kappaL', si]; headerLatex{cntr} = ['\kappa_L^{', si, '}']; cntr = cntr + 1;
               end
            end
            sz = cntr - 1;
        end

        function [values, sz] = getValues_Properties(obj)
            hasThermal_abcd = ~isempty(obj.c_d_d3D);
            hasTA = (obj.mode == 21);
            cntr = 1;
            %K_mu_E_nu_lambdaC12_C11_K3D
            values(cntr) = obj.K_mu_E_nu_lambdaC12_C11_K3D(1); cntr = cntr + 1;
            values(cntr) = obj.K_mu_E_nu_lambdaC12_C11_K3D(2); cntr = cntr + 1;
            values(cntr) = obj.K_mu_E_nu_lambdaC12_C11_K3D(3); cntr = cntr + 1;
            values(cntr) = obj.K_mu_E_nu_lambdaC12_C11_K3D(4); cntr = cntr + 1;
            values(cntr) = obj.K_mu_E_nu_lambdaC12_C11_K3D(5); cntr = cntr + 1;
            values(cntr) = obj.K_mu_E_nu_lambdaC12_C11_K3D(6); cntr = cntr + 1;
            values(cntr) = obj.K_mu_E_nu_lambdaC12_C11_K3D(7); cntr = cntr + 1;
            [m, n] = size(obj.Dnormal);
            for i = 1:m
                is = num2str(i);
                for j = i:n
                    js = num2str(j);
                    values(cntr) = obj.Dnormal(i, j); cntr = cntr + 1;
                end
            end
            if (hasTA)
                % muL_cLzn_czl_EL_nuL_dzmnuL
                values(cntr) = obj.muL_cLzn_czl_EL_nuL_dzmnuL(1); cntr = cntr + 1;
                values(cntr) = obj.muL_cLzn_czl_EL_nuL_dzmnuL(2); cntr = cntr + 1;
                values(cntr) = obj.muL_cLzn_czl_EL_nuL_dzmnuL(3); cntr = cntr + 1;
                values(cntr) = obj.muL_cLzn_czl_EL_nuL_dzmnuL(4); cntr = cntr + 1;
                values(cntr) = obj.muL_cLzn_czl_EL_nuL_dzmnuL(5); cntr = cntr + 1;
                values(cntr) = obj.muL_cLzn_czl_EL_nuL_dzmnuL(6); cntr = cntr + 1;
            end

            if (hasThermal_abcd)
                % c_d_d3D
                values(cntr) = obj.c_d_d3D(1); cntr = cntr + 1;
                values(cntr) = obj.c_d_d3D(2); cntr = cntr + 1;
                values(cntr) = obj.c_d_d3D(3); cntr = cntr + 1;
                if (hasTA)
                    % cL_d3DL
                    values(cntr) = obj.cL_d3DL(1); cntr = cntr + 1;
                    values(cntr) = obj.cL_d3DL(2); cntr = cntr + 1;
                end
            end
            
            for HCL_i = 1:obj.HCL_num
                % HCL_kappa
                values(cntr) = obj.HCL_kappa(HCL_i); cntr = cntr + 1;
            end
            if (hasTA)
               % HCL_kappaL
               for HCL_i = 1:obj.HCL_num
                    values(cntr) = obj.HCL_kappaL(HCL_i); cntr = cntr + 1;
               end
            end
            sz = cntr - 1;
        end

        function [header, sz, headerLatex] = getHeader_ABab(obj)
            hasThermal_abcd = ~isempty(obj.c_d_d3D);
            hasTA = (obj.mode == 21);
            cntr = 1;
            %A_K_mu_muL
            header{cntr} = 'AK'; headerLatex{cntr} = 'A_K'; cntr = cntr + 1;
            header{cntr} = 'Amu'; headerLatex{cntr} = 'A_{\mu}'; cntr = cntr + 1;
            header{cntr} = 'ATT11'; headerLatex{cntr} = 'A_{TT,11}'; cntr = cntr + 1;
            header{cntr} = 'ATT12'; headerLatex{cntr} = 'A_{TT,12}'; cntr = cntr + 1;
            if (hasTA)
                header{cntr} = 'AmuL'; headerLatex{cntr} = 'A_{\mu_L}'; cntr = cntr + 1;
            end
            %B_K_mu_muL
            header{cntr} = 'BK'; headerLatex{cntr} = 'B_K'; cntr = cntr + 1;
            header{cntr} = 'Bmu'; headerLatex{cntr} = 'B_{\mu}'; cntr = cntr + 1;
            header{cntr} = 'BTT11'; headerLatex{cntr} = 'B_{TT,11}'; cntr = cntr + 1;
            header{cntr} = 'BTT12'; headerLatex{cntr} = 'B_{TT,12}'; cntr = cntr + 1;
            if (hasTA)
                header{cntr} = 'BmuL'; headerLatex{cntr} = 'B_{\mu_L}'; cntr = cntr + 1;
            end
            jNames = {'L', 't'};
            if (hasTA)
                zs = jNames{1};
                % az_bz_bLz_BLz;
                header{cntr} = ['aT', zs]; headerLatex{cntr} = ['a_{T', zs, '}']; cntr = cntr + 1;
                header{cntr} = ['bT', zs]; headerLatex{cntr} = ['b_{T', zs, '}']; cntr = cntr + 1;
                header{cntr} = ['bL', zs]; headerLatex{cntr} = ['b_{L', zs, '}']; cntr = cntr + 1;
                header{cntr} = ['BL', zs]; headerLatex{cntr} = ['B_{L', zs, '}']; cntr = cntr + 1;
            end

            if (hasThermal_abcd)
                % a_b_bL
                ts = jNames{2};
                header{cntr} = ['aT', ts]; headerLatex{cntr} = ['a_{T', ts, '}']; cntr = cntr + 1;
                header{cntr} = ['bT', ts]; headerLatex{cntr} = ['b_{T', ts, '}']; cntr = cntr + 1;
                if (hasTA)
                    header{cntr} = ['bL', ts]; headerLatex{cntr} = ['b_{L', ts, '}']; cntr = cntr + 1;
                end
            end

            for HCL_i = 1:obj.HCL_num
                % HCL_A, HCL_B, HCL_AL, HCL_BL
                si = num2str(HCL_i);
                header{cntr} = ['Akappa', si]; headerLatex{cntr} = ['A_{\kappa_', si, '}']; cntr = cntr + 1;
                header{cntr} = ['Bkappa', si]; headerLatex{cntr} = ['B_{\kappa_', si, '}']; cntr = cntr + 1;
                if (hasTA)
                    header{cntr} = ['AkappaL', si]; headerLatex{cntr} = ['A_{\kappa_{L,', si, '}}']; cntr = cntr + 1;
                    header{cntr} = ['BkappaL', si]; headerLatex{cntr} = ['B_{\kappa_{L,', si, '}}']; cntr = cntr + 1;
                end
            end
            sz = cntr - 1;
        end

        function [values, sz] = getValues_ABab(obj)
            hasThermal_abcd = ~isempty(obj.c_d_d3D);
            hasTA = (obj.mode == 21);
            cntr = 1;
            %A_K_mu_muL
            AK = obj.A_K_mu_muL(1);
            Amu = obj.A_K_mu_muL(2);
            values(cntr) = AK; cntr = cntr + 1;
            values(cntr) = Amu; cntr = cntr + 1;
            A11 = 0.5 * (AK + Amu);
            A12 = 0.5 * (AK - Amu);
            values(cntr) = A11; cntr = cntr + 1;
            values(cntr) = A12; cntr = cntr + 1;
            if (hasTA)
                values(cntr) = obj.A_K_mu_muL(3); cntr = cntr + 1;
            end
            %B_K_mu_muL
            BK = obj.B_K_mu_muL(1);
            Bmu = obj.B_K_mu_muL(2);
            values(cntr) = BK; cntr = cntr + 1;
            values(cntr) = Bmu; cntr = cntr + 1;
            B11 = 0.5 * (BK + Bmu);
            B12 = 0.5 * (BK - Bmu);
            values(cntr) = B11; cntr = cntr + 1;
            values(cntr) = B12; cntr = cntr + 1;
            if (hasTA)
                values(cntr) = obj.B_K_mu_muL(3); cntr = cntr + 1;
            end
            if (hasTA)
                % az_bz_bLz_BLz;
                values(cntr) = obj.az_bz_bLz_BLz(1); cntr = cntr + 1;
                values(cntr) = obj.az_bz_bLz_BLz(2); cntr = cntr + 1;
                values(cntr) = obj.az_bz_bLz_BLz(3); cntr = cntr + 1;
                values(cntr) = obj.az_bz_bLz_BLz(4); cntr = cntr + 1;
            end

            if (hasThermal_abcd)
                % a_b_bL
                values(cntr) = obj.a_b_bL(1); cntr = cntr + 1;
                values(cntr) = obj.a_b_bL(2); cntr = cntr + 1;
                if (hasTA)
                    values(cntr) = obj.a_b_bL(3); cntr = cntr + 1;
                end
            end

            for HCL_i = 1:obj.HCL_num
                % HCL_A, HCL_B, HCL_AL, HCL_BL
                si = num2str(HCL_i);
                values(cntr) = obj.HCL_A(HCL_i); cntr = cntr + 1;
                values(cntr) = obj.HCL_B(HCL_i); cntr = cntr + 1;
                if (hasTA)
                    values(cntr) = obj.HCL_AL(HCL_i); cntr = cntr + 1;
                    values(cntr) = obj.HCL_BL(HCL_i); cntr = cntr + 1;
                end
            end
            sz = cntr - 1;
        end

        % vf is the vf of all inclusions
        function [values_star, values_ABab, headerProperties, header_ABab, headerProperties_Latex, header_ABab_Latex] = getValuesHeader_PropertiesStar_ABab(h, pjs, vf, provideHeader)
            if (nargin < 3)
                vf = 0.0;
            end
            if (nargin < 4)
                provideHeader = 1;
            end
            values_star = h.getValues_Properties();
            values_star = [vf, values_star];

            num_mat = length(pjs);
            values_ABab = cell(1, num_mat);
            for j = 1:num_mat
                values = pjs{j}.getValues_ABab();
                values = [vf, values];
                values_ABab{j} = values;
            end
            headerProperties = cell(0);
            header_ABab = cell(0);
            headerProperties_Latex = cell(0);
            header_ABab_Latex = cell(0);
            if (provideHeader)
                [headerProperties, headersz, headerProperties_Latex] = h.getHeader_Properties();
                headerProperties = [{'vf'}, headerProperties];
                headerProperties_Latex = [{'c_I'}, headerProperties_Latex];
                [header_ABab, header_ABabsz, header_ABab_Latex] = h.getHeader_ABab();
                header_ABab = [{'vf'}, header_ABab];
                header_ABab_Latex = [{'c_I'}, header_ABab_Latex];
            end
        end
        
        % h: is the homogenized field
        % pfs: are phases
        % isSelfConsistent: true Bj = Aj fj/f*, false Bj = Aj fj/fM; M matr
        function [ho, pjos] = Compute_thermomechAfterKmumuLStar(h, hasThermal_abcd, pjs, fs, AKs, K_star, Amus, mu_star, AmuLs, muL_star, isSelfConsistent)
            
            ho = h;
            pjos = pjs;

            num_mat = length(fs);
            mode = pjos{1}.mode;
            dim = 2;
            pstn = (mode == 21);
            if (mode == 3)
                dim = 3;
            end
            ho.mode = mode;
            ho.dim = dim;

            sz_AKs = length(AKs);
            % for 2 materials, we can fill some missing numbers
            if (num_mat == 2)
                fm = fs(1);
                fi = 1 - fm;
                Km = pjos{1}.K_mu_E_nu_lambdaC12_C11_K3D(1);
                Ki = pjos{2}.K_mu_E_nu_lambdaC12_C11_K3D(1);
                mum = pjos{1}.K_mu_E_nu_lambdaC12_C11_K3D(2);
                mui = pjos{2}.K_mu_E_nu_lambdaC12_C11_K3D(2);
                if (isempty(AKs))
                    denom = Ki - Km;
                    if (abs(denom) < h.relTol * Km)
                        AKs(1) = 1.0;
                        AKs(2) = 1.0;
                    else
                        AKs(2) = (K_star - Km) / denom;
                        AKs(1) = (1 - AKs(2)) / fm;
                        AKs(2) = AKs(2) / fi;
                    end
                elseif (K_star == 0)
                    K_star = fm * Km * AKs(1) + fi * Ki * AKs(2);
                end
                if (isempty(Amus))
                    denom = mui - mum;
                    if (abs(denom) < h.relTol * mum)
                        Amus(1) = 1.0;
                        Amus(2) = 1.0;
                    else
                        Amus(2) = (mu_star - mum) / denom;
                        Amus(1) = (1 - Amus(2)) / fm;
                        Amus(2) = Amus(2) / fi;
                    end
                elseif (mu_star == 0)
                    mu_star = fm * mum * Amus(1) + fi * mui * Amus(2);
                end

                if (pstn)
                    muLm = pjos{1}.muL_cLzn_czl_EL_nuL_dzmnuL(1);
                    muLi = pjos{2}.muL_cLzn_czl_EL_nuL_dzmnuL(1);

                    if (isempty(AmuLs))
                        denom = muLi - muLm;
                        if (abs(denom) < h.relTol * muLm)
                            AmuLs(1) = 1.0;
                            AmuLs(2) = 1.0;
                        else
                            AmuLs(2) = (muL_star - muLm) / denom;
                            AmuLs(1) = (1 - AmuLs(2)) / fm;
                            AmuLs(2) = AmuLs(2) / fi;
                        end
                    elseif (muL_star == 0)
                        muL_star = fm * muLm * AmuLs(1) + fi * muLi * AmuLs(2);
                    end
                end               
            end

            % transverse or 3D properties
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            ho.K_mu_E_nu_lambdaC12_C11_K3D(1) = K_star;
            ho.K_mu_E_nu_lambdaC12_C11_K3D(2) = mu_star;
            % not E, nu, lambda will be overwritten for pstn later. So,
            % this is only valid for 3D; I'm not sure about p-sts
            if (~pstn)
                [E_star, nu_star, lambda_C12_star, C11_star] = Kmu2_Enulambda(K_star, mu_star, mode);
                ho.K_mu_E_nu_lambdaC12_C11_K3D(3) = E_star;
                ho.K_mu_E_nu_lambdaC12_C11_K3D(4) = nu_star;
                ho.K_mu_E_nu_lambdaC12_C11_K3D(5) = lambda_C12_star;
                ho.K_mu_E_nu_lambdaC12_C11_K3D(6) = C11_star;
                ho.K_mu_E_nu_lambdaC12_C11_K3D(7) = K_star;
                Einv = 1.0 / E_star;
                nuEinv = -nu_star * Einv;
                Dnormal = nuEinv * ones(dim, dim);
                for i = 1:dim
                    Dnormal(i, i) = Einv;
                end
                ho.Dnormal = Dnormal;
            end

            cL_star = 0.0;
            d_star = 0.0;
            %% setting A,B(K,mu) in each phase
            InvK_star = 1.0 / K_star;
            Akm1s = zeros(1, num_mat);
            Ks = zeros(1, num_mat);
            InvKs = zeros(1, num_mat);
            mus = zeros(1, num_mat);
            BKs = zeros(1, num_mat);
            BKm1s = zeros(1, num_mat);
            Bmus = zeros(1, num_mat);

            KmumuL4B = [K_star, mu_star, muL_star];
            if (isSelfConsistent == 0)
                KmumuL4B = [pjos{1}.K_mu_E_nu_lambdaC12_C11_K3D(1), pjos{1}.K_mu_E_nu_lambdaC12_C11_K3D(2), 0];
                if (pstn)
                    KmumuL4B(3) = pjos{1}.muL_cLzn_czl_EL_nuL_dzmnuL(1);
                end
            end
            for j = 1:num_mat
                Akm1s(j) = AKs(j) - 1;
                pjos{j}.A_K_mu_muL(1) = AKs(j);
                pjos{j}.A_K_mu_muL(2) = Amus(j);
                Ks(j) = pjos{j}.K_mu_E_nu_lambdaC12_C11_K3D(1);
                InvKs(j) = 1.0 / Ks(j);
                BKs(j) = AKs(j) * Ks(j) / KmumuL4B(1);
                BKm1s(j) = BKs(j) - 1;
                pjos{j}.B_K_mu_muL(1) = BKs(j);
                mus(j) = pjos{j}.K_mu_E_nu_lambdaC12_C11_K3D(2);
                Bmus(j) = Amus(j) * mus(j) / KmumuL4B(2);
                pjos{j}.B_K_mu_muL(2) = Bmus(j);
                if (pstn)
                    pjos{j}.A_K_mu_muL(3) = AmuLs(j);
                    muLj = pjos{j}.muL_cLzn_czl_EL_nuL_dzmnuL(1);
                    BmuLj = AmuLs(j) * muLj / KmumuL4B(3);
                    pjos{j}.B_K_mu_muL(3) = BmuLj;
                end
            end

            l_star = 0;
            n_star = 0;
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            if (pstn) % plane-strain, Longitudinal properties
                dimInv = 0.5;
                ho.muL_cLzn_czl_EL_nuL_dzmnuL(1) = muL_star;
                ls = zeros(1, num_mat);
                ns = zeros(1, num_mat);

                % l_star: %l* = sum_j f_j l_j AK_j
                for j = 1:num_mat
                    ls(j) = pjos{j}.muL_cLzn_czl_EL_nuL_dzmnuL(3);
                    l_star = l_star + fs(j) * ls(j) * AKs(j);
                end
                ho.muL_cLzn_czl_EL_nuL_dzmnuL(3) = l_star;
                dz_star = -dimInv * InvK_star * l_star;

                % n_star & azs
                azs = zeros(1, num_mat);
                bzs = zeros(1, num_mat);
                dzs = zeros(1, num_mat);
                % n_star = sum_j fj (nj + dim * az_j * lj)
                for j = 1:num_mat
                    % (A1j - 1)(Cj - C*)^-1(czj - cz*) = 
                    % (A1j - 1)(lj -l*)/(Kj - K*)/dim
                    azs(j) = dimInv * Akm1s(j) * (ls(j) - l_star) / (Ks(j) - K_star);
                    dzs(j) = -ls(j) *dimInv * InvKs(j);
                    % (B1j - 1)(Dj - D*)^-1(dzj - dz*) = 
                    % (B1j - 1)(dzj -dz*)/(InvKj - InvK*)*dim
                    bzs(j) = dim * BKm1s(j) * (dzs(j) - dz_star) / (InvKs(j) - InvK_star);
                    ns(j) = pjos{j}.muL_cLzn_czl_EL_nuL_dzmnuL(2);
                    n_star = n_star + fs(j) * (ns(j) + dim * azs(j) * ls(j));
                end
                ho.muL_cLzn_czl_EL_nuL_dzmnuL(2) = n_star;

%                [E_star_incorrect, nu_star_incorrect, lambda_star_incorrect] = Kmu2_Enulambda(K_star, mu_star, mode);
                [E_star, nu_star, EL_star, nuL_star, lambda_C12_star, K3D_star, C11_star, Dnormal, Cnormal] = TI_K_mu_n_l_to_E_nu_EL_nuL(K_star, mu_star, n_star, l_star);
                ho.K_mu_E_nu_lambdaC12_C11_K3D(3) = E_star;
                ho.K_mu_E_nu_lambdaC12_C11_K3D(4) = nu_star;
                ho.K_mu_E_nu_lambdaC12_C11_K3D(5) = lambda_C12_star;
                ho.K_mu_E_nu_lambdaC12_C11_K3D(6) = C11_star;
                ho.K_mu_E_nu_lambdaC12_C11_K3D(7) = K3D_star;
                ho.Dnormal = Dnormal;

                ho.muL_cLzn_czl_EL_nuL_dzmnuL(4) = EL_star;
                ho.muL_cLzn_czl_EL_nuL_dzmnuL(5) = nuL_star;
                ho.muL_cLzn_czl_EL_nuL_dzmnuL(6) = dz_star;

                if (ho.b_sigxpy2z_nSig_csigL)
                    if (~hasThermal_abcd)
                        [sigxpy2z, nSig, csigL] = TI_K_n_l_dz_cL_d_2_sigxpy2z_nSig_csigL(K_star, n_star, l_star, dz_star, hasThermal_abcd, cL_star, d_star);
                        ho.sigxpy2z_nSig_csigL = zeros(1, 3);
                        ho.sigxpy2z_nSig_csigL(1) = sigxpy2z;
                        ho.sigxpy2z_nSig_csigL(2) = nSig;
                        %ho.sigxpy2z_nSig_csigL(3) = csigL;
                    end
                end
                    
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% bLz & BLz
                bLzs = zeros(1, num_mat);
                BLzs = zeros(1, num_mat);
                for j = 1:num_mat
                    % BLzj = lj A1j / dim / K*
                    BLzs(j) = dimInv * InvK_star * ls(j) * AKs(j);
                    % blzj = dim lj (A1j dz_star + azj) + nj 
                    bLzs(j) = dim * ls(j) * (AKs(j) * dz_star + azs(j)) + ns(j);
                end

                %%%%%%%%%%%%%%%%%%%%%%%%%%%%% storing solution in phase j
                for j = 1:num_mat
                    az_bz_bLz_BLz = zeros(1, 4);
                    az_bz_bLz_BLz(1) = azs(j);
                    az_bz_bLz_BLz(2) = bzs(j);
                    az_bz_bLz_BLz(3) = bLzs(j);
                    az_bz_bLz_BLz(4) = BLzs(j);
                    pjos{j}.az_bz_bLz_BLz = az_bz_bLz_BLz;
                end

                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% debugging
                if (ho.dbgPrint == 1)
                    bzOtherWays = zeros(1, num_mat);
                    for j = 1:num_mat
                        bzOtherWays(j) = dim * (BKs(j) * K_star * dz_star + Ks(j) * azs(j)) + ls(j);
                    end
                    del_bzs = bzOtherWays - bzs

                    % dz_star: (-nuL_star) %dz_star = sum_j f_j dz_j BK_j
                    dz_star_direct = 0.0;
                    for j = 1:num_mat
                        dz_star_direct = dz_star_direct + fs(j) * dzs(j) * BKs(j);
                    end
                    dz_star
                    dz_star_direct
                    del_dz = dz_star - dz_star_direct
                end
            end % mechanical pstn

            if (hasThermal_abcd == 0)
                return;
            end
            % from here we have thermal_abcd
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

            %%% transverse/3D c* and d*
            cs = zeros(1, num_mat);
            ds = zeros(1, num_mat);
            as = zeros(1, num_mat);
            bs = zeros(1, num_mat);
            bLs = zeros(1, num_mat);

            for j = 1:num_mat
                cs(j) = pjos{j}.c_d_d3D(1);
                ds(j) = pjos{j}.c_d_d3D(2); %-cs(j) *dimInv * InvKs(j);
            end

            % c_star
            c_star = 0.0; %c* = sum_j f_j c_j AK_j
            for j = 1:num_mat
                c_star = c_star + fs(j) * cs(j) * AKs(j);
            end
            d_star = -dimInv * InvK_star * c_star;

            for j = 1:num_mat
                % (A1j - 1)(Cj - C*)^-1(cj - c*) = 
                % (A1j - 1)(cj -c*)/(Kj - K*)/dim
                as(j) = dimInv * Akm1s(j) * (cs(j) - c_star) / (Ks(j) - K_star);
                % (B1j - 1)(Dj - D*)^-1(dj - d*) = 
                % (B1j - 1)(dj -d*)/(InvKj - InvK*)*dim
                bs(j) = dim * BKm1s(j) * (ds(j) - d_star) / (InvKs(j) - InvK_star);
            end

            if (pstn) % plane-strain, Longitudinal properties
                cLs = zeros(1, num_mat);
                cL_star = 0.0;
                % cL_star = sum_j fj (cLj + dim * a_j * lj)
                for j = 1:num_mat
                    cLs(j) = pjos{j}.cL_d3DL(1);
                    cL_star = cL_star + fs(j) * (cLs(j) + dim * as(j) * ls(j));
                end

                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% bLs
                for j = 1:num_mat
                    % blj = dim lj (A1j d_star + aj) + cLj
                    bLs(j) = dim * ls(j) * (AKs(j) * d_star + as(j)) + cLs(j);
                end
            end

            if (ho.dbgPrint)
                d_starTmp = d_star
            end
            [d3D_star, d_star, d3DL_star] = c_cL_to_d_d3D(c_star, K_star, mode, cL_star, l_star, n_star);
            if (ho.dbgPrint)  
                d_star  
            end
            
            ho.c_d_d3D = zeros(1, 3);
            ho.c_d_d3D(1) = c_star; 
            ho.c_d_d3D(2) = d_star; 
            ho.c_d_d3D(3) = d3D_star; 
            
            ho.cL_d3DL = zeros(1, 2);
            ho.cL_d3DL(1) = cL_star;
            ho.cL_d3DL(2) = d3DL_star;

            %%%%%%%%%%%%%%%%%%%%%%%%%%%%% storing solution in phase j
            for j = 1:num_mat
                a_b_bL = zeros(1, 3);
                a_b_bL(1) = as(j);
                a_b_bL(2) = bs(j);
                a_b_bL(3) = bLs(j);
                pjos{j}.a_b_bL = a_b_bL;
            end
            if (ho.b_sigxpy2z_nSig_csigL)
                [sigxpy2z, nSig, csigL] = TI_K_n_l_dz_cL_d_2_sigxpy2z_nSig_csigL(K_star, n_star, l_star, dz_star, hasThermal_abcd, cL_star, d_star);
                ho.sigxpy2z_nSig_csigL = zeros(1, 3);
                ho.sigxpy2z_nSig_csigL(1) = sigxpy2z;
                ho.sigxpy2z_nSig_csigL(2) = nSig;
                ho.sigxpy2z_nSig_csigL(3) = csigL;
            end

            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% debugging
            if (ho.dbgPrint == 1)
                bOtherWays = zeros(1, num_mat);
                for j = 1:num_mat
                    bOtherWays(j) = dim * (BKs(j) * K_star * d_star + Ks(j) * as(j)) + cs(j);
                end
                del_bs = bOtherWays - bs

                % d_star: %d_star = sum_j f_j d_j BK_j
                d_star_direct = 0.0;
                for j = 1:num_mat
                    d_star_direct = d_star_direct + fs(j) * ds(j) * BKs(j);
                end
                d_star
                d_star_direct
                del_d = d_star - d_star_direct

                d_star_formula = d3D_star + nuL_star * d3DL_star
                d_star
                del_d_star = d_star - d_star_formula
            end
        end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        % h: is the homogenized field
        % pfs: are phases
        function [ho, pjos] = Compute_HCL_After_HCL_star(h, pjs, fs, A_HCLs, HCL_kappa_star, isSelfConsistent)
            % A_HCLs is indexed as A_HCLs(HCL_i, j) HCL_i
            % is the HCL_i property number i
            ho = h;
            pjos = pjs;

            num_mat = length(fs);
            mode = pjos{1}.mode;
            dim = 2;
            pstn = (mode == 21);
            if (mode == 3)
                dim = 3;
            end
            ho.mode = mode;
            ho.dim = dim;

            HCL_num = pjos{1}.HCL_num;
            ho.HCL_num = HCL_num;
            for i = 2:num_mat
                if (pjos{i}.HCL_num ~= HCL_num)
                    fprintf(1, 'HCL numbers are not the same: pjos{i}.HCL_num = %d, HCL_num = %d\n', pjos{i}.HCL_num, HCL_num);
                    pause;
                end
            end
            A_HCLs_sz = length(A_HCLs);
            if (A_HCLs_sz == 0)
                A_HCLs = zeros(HCL_num, num_mat);
            end

            % for 2 materials, we can fill some missing numbers
            if (num_mat == 2)
                fm = fs(1);
                fi = 1 - fm;
                kappa_m = pjos{1}.HCL_kappa;
                kappa_i = pjos{2}.HCL_kappa;
                if (A_HCLs_sz == 0)
                    As = zeros(1, 2);
                    for HCL_i = 1:HCL_num
                        denom = kappa_i(HCL_i) - kappa_m(HCL_i);
                        if (abs(denom) < h.relTol * kappa_m(HCL_i))
                            As(1) = 1.0;
                            As(2) = 1.0;
                        else
                            As(2) = (HCL_kappa_star(HCL_i) - kappa_m(HCL_i)) / denom;
                            As(1) = (1 - As(2)) / fm;
                            As(2) = As(1) / fi;
                        end
                        A_HCLs(HCL_i, 1) = As(1);
                        A_HCLs(HCL_i, 2) = As(2);
                    end
                elseif (isempty(HCL_kappa_star))
                    HCL_kappa_star = zeros(1, A_HCLs_sz);
                    for HCL_i = 1:HCL_num
                        HCL_kappa_star(HCL_i) = fm * kappa_m(HCL_i) * A_HCLs(HCL_i, 1) + fi * kappa_i(HCL_i) * A_HCLs(HCL_i, 2);
                    end
                end
            end

            ho.HCL_kappa = HCL_kappa_star;

            % for B
            HCL_kappaDenom = HCL_kappa_star;
            if (isSelfConsistent == 0)
                HCL_kappaDenom = pjos{1}.HCL_kappa;
            end
            for j = 1:num_mat
                pjos{j}.HCL_A = zeros(1, HCL_num);
                pjos{j}.HCL_B = zeros(1, HCL_num);
                for HCL_i = 1:HCL_num
                    A = A_HCLs(HCL_i, j);
                    B = A * pjos{j}.HCL_kappa(HCL_i) / HCL_kappaDenom(HCL_i);
                    pjos{j}.HCL_A(HCL_i) = A;
                    pjos{j}.HCL_B(HCL_i) = B;
                end
            end
            if (pstn)
                ho.HCL_kappaL = zeros(1, HCL_num);
                for j = 1:num_mat
                    pjos{j}.HCL_AL = ones(1, HCL_num);
                    pjos{j}.HCL_BL = zeros(1, HCL_num);
                end
                ps = zeros(1, num_mat);
                for HCL_i = 1:HCL_num
                    for j = 1:num_mat
                        ps(j) = pjos{j}.HCL_kappaL(HCL_i);
                    end
                    [pstar, As, Bs] = Homogenize_Voigt(ps, fs, 1);
                    ho.HCL_kappaL(HCL_i) = pstar;
                    for j = 1:num_mat
                        pjos{j}.HCL_BL(HCL_i) = Bs(j);
                    end
                end
            end
        end

        function [ho, pjos] = Compute_thermomech_HCL_MTDD(h, hasThermal_abcd, pjs, fs, isMT)
            pjos = pjs;
            num_mat = length(fs);
            mode = pjos{1}.mode;
            doCorrection = isMT;
            Ks = zeros(1, num_mat);
            mus = zeros(1, num_mat);
            for j = 1:num_mat
                Ks(j) = pjos{j}.K_mu_E_nu_lambdaC12_C11_K3D(1);
                mus(j) = pjos{j}.K_mu_E_nu_lambdaC12_C11_K3D(2);
            end
            [K_star, mu_star, AKs, Amus] = Homogenize_Kmu_Isotropic_base(Ks, mus, fs, mode, doCorrection);
            AmuLs = [];
            muL_star = 0;
            pstn = (mode == 21);
            if (pstn)
                muLs = zeros(1, num_mat);
                for j = 1:num_mat
                    muLs(j) = pjos{j}.muL_cLzn_czl_EL_nuL_dzmnuL(1);
                end
            end
            [muL_star, AmuLs] = Homogenize_2ndOrderTen_Isotropic_base(muLs, fs, mode, doCorrection);
            isSelfConsistent = isMT;
            [ho, pjos] = h.Compute_thermomechAfterKmumuLStar(hasThermal_abcd, pjs, fs, AKs, K_star, Amus, mu_star, AmuLs, muL_star, isSelfConsistent);

            HCL_num = pjos{1}.HCL_num;
            if (HCL_num > 0)
                ho.HCL_kappa = zeros(1, HCL_num);
                A_HCLs = zeros(HCL_num, num_mat);
                ps = zeros(1, num_mat);
                for HCL_i = 1:HCL_num
                    for j = 1:num_mat
                        ps(j) = pjos{j}.HCL_kappa(HCL_i);
                    end
                    [ho.HCL_kappa(HCL_i), As] = Homogenize_2ndOrderTen_Isotropic_base(ps, fs, mode, doCorrection);
                    for j = 1:num_mat
                        A_HCLs(HCL_i, j) = As(j);
                    end
                end
                [ho, pjos] = ho.Compute_HCL_After_HCL_star(pjos, fs, A_HCLs, ho.HCL_kappa, isSelfConsistent);
            end
        end

        % Hill (Hi): Hill, R., "Theory of Mechanical Properties of Fibre-Strengthened Materials—I. Elastic Behaviour," Journal of the Mechanics and Physics of Solids, Vol. 12, 1964, pp. 199-212.
        % Hashin (Ha): Hashin, Z. "Analysis of cracked laminates: a variational approach." Mechanics of materials 4.2 (1985): 121-136.
        
        % stars are stiffness muL + ([K, mu, n, l] vs [E, nu, EL, nuL])
        % formula for mu is only in Ha 3.2.15 and is used in all options below
        % E, and nu are in none of them and are obtained from inversion of
        % stiffness (redundant calculation)

        % I suppose all end up with the same values
        % DD -> Dilute
        % MT -> Mori Tanaka
        % CCA_energies  -> uses U_ene and K_ene (energies) from Hill as much
        % CCA_Gm        -> uses Gm (I think consistent with MT and Eshelby
        % CCA_K         -> first calculates K then l, EL, nuL calculated

       function [ho, pjos] = Compute_thermomech_DD_MT_CCA(h, hasThermal_abcd, pjs, fs, methodName)
           if nargin < 5
               methodName = 'MT';
           end
           isSelfConsistent = 1;
           if (strcmp(methodName, 'DD') == 1)
               isMT = 0;
               isSelfConsistent = 0;
               [ho, pjos] = h.Compute_thermomech_HCL_MTDD(hasThermal_abcd, pjs, fs, isMT);
               return;
           end
            num_mat = length(fs);
            mode = pjs{1}.mode;
            if ((strcmp(methodName, 'MT') == 1) || (mode ~= 21) || (num_mat ~= 2)) %I'll report MT instead (which I supposed is the same even for pln strain, 2 phase case
                [ho, pjos] = h.Compute_thermomech_HCL_MTDD(hasThermal_abcd, pjs, fs, 1);
                return;
            end
            pjos = pjs;
            CCA_energies = (strcmp(methodName, 'CCA_energies') == 1);
            CCA_Gm = (strcmp(methodName, 'CCA_Gm') == 1);
            CCA_K = (strcmp(methodName, 'CCA_K') == 1);

            % stiffness values
            Km = pjs{1}.K_mu_E_nu_lambdaC12_C11_K3D(1);
            Ki = pjs{2}.K_mu_E_nu_lambdaC12_C11_K3D(1);
            mum = pjs{1}.K_mu_E_nu_lambdaC12_C11_K3D(2);
            mui = pjs{2}.K_mu_E_nu_lambdaC12_C11_K3D(2);
            % TI
            muLm = pjs{1}.muL_cLzn_czl_EL_nuL_dzmnuL(1);
            muLi = pjs{2}.muL_cLzn_czl_EL_nuL_dzmnuL(1);
            nm = pjs{1}.muL_cLzn_czl_EL_nuL_dzmnuL(2);
            ni = pjs{2}.muL_cLzn_czl_EL_nuL_dzmnuL(2);
            lm = pjs{1}.muL_cLzn_czl_EL_nuL_dzmnuL(3);
            li = pjs{2}.muL_cLzn_czl_EL_nuL_dzmnuL(3);

            % E, nu's 
            Em = pjs{1}.K_mu_E_nu_lambdaC12_C11_K3D(3);
            Ei = pjs{2}.K_mu_E_nu_lambdaC12_C11_K3D(3);
            num = pjs{1}.K_mu_E_nu_lambdaC12_C11_K3D(4);
            nui = pjs{2}.K_mu_E_nu_lambdaC12_C11_K3D(4);
            % TI
            ELm = pjs{1}.muL_cLzn_czl_EL_nuL_dzmnuL(4);
            ELi = pjs{2}.muL_cLzn_czl_EL_nuL_dzmnuL(4);
            nuLm = pjs{1}.muL_cLzn_czl_EL_nuL_dzmnuL(5);
            nuLi = pjs{2}.muL_cLzn_czl_EL_nuL_dzmnuL(5);
            
            vm = fs(1);
            vi = fs(2);

            % muL is decoupled from the other 4 and is computed as follows,
            % Ha 3.2.9
            delmuL = muLi - muLm;
            muL_star = muLm + vi * delmuL / (1.0 + 0.5 * vm * delmuL / muLm);

            % same mu_star formula is used for all
            % Ha 3.2.13
            delmu = (mui - mum);
            mu_star = mum + vi * delmu / (1.0 + delmu * 0.5 * vm * (Km + 2.0 * mum) / (mum * (Km + mum)));

            invKm = 1.0 / Km;
            invKi = 1.0 / Ki;
            
            % in all mu_star (and muL_star, not related to these properties) are already calculated
            if (CCA_Gm) % Formulas that have Gm in them
                delnuL = nuLi - nuLm;
                Kimum = Ki + mum;
                Kmmum = Km + mum;
                Kimumvm = Kimum * vm;
                Kmmumvi = Kmmum * vi;
                denom = Kimumvm + Kmmumvi;
                invDenom = 1.0 / denom;

                K_star = (Km * Kimumvm + Ki * Kmmumvi) * invDenom; % Hi 3.6 & Ha 3.2.6
                l_star = (lm * Kimumvm + li * Kmmumvi) * invDenom; % Hi 3.6
                dell = (li - lm);
                n_star = vi * ni + vm * nm - vi * vm * dell * dell / denom; % Hi 3.8
                invDenomOther = 1.0 / (vi / Km + vm / Ki + 1.0 / mum);
                EL_star = vi * ELi + vm * ELm + 4.0 * vi * vm * delnuL * delnuL* invDenomOther; % Hi 3.9 & Ha 3.2.7
                nuL_star = vi * nuLi + vm * nuLm + delnuL * (invKm - invKi) * vi * vm * invDenomOther; % Ha 3.2.8
            else
                Kv = (vm * Km + vi * Ki);
                delnuL = nuLi - nuLm;
                denom = vi * Km + vm * Ki + mum; % Hi 3.10
                V_ene = 0.5 * vi * vm  / denom;
                delK = (Ki - Km);
                K_star = Kv - 2.0 * delK * delK * V_ene; % Hi 2.14
                if (CCA_energies) % K_star already calculated
                    % K_star: Hi 2.14 (shown above)
                    dell = (li - lm);
                    n_star = vi * ni + vm * nm - 2.0 * dell * dell* V_ene; % Hi 2.13
                    l_star = vi * li + vm * lm + dell / delK * (K_star - Kv); % Hi 2.2
    
                    U_ene = 2.0 * vi * vm  / (vi * invKm + vm * invKi + 1.0 / mum); % Hi 3.10
                    EL_star = vi * ELi + vm * ELm + 2.0 * delnuL * delnuL * U_ene; % Hi 2.11
                    nuL_star = 0.5 * l_star / K_star;
                elseif (CCA_K) % K_star already calculated
                    dell = (li - lm);
                    l_star = vi * li + vm * lm + dell / delK * (K_star - Kv); % Hi 2.2
                    delinvK = invKi - invKm;
                    invKv = vi * invKi + vm * invKm;
                    delKInv = invKv - 1.0 / K_star;
                    tmp = delnuL / delinvK;
                    nuLv = vi * nuLi + vm * nuLm;
                    ELv = vi * ELi + vm * ELm;
                    nuL_star = nuLv - tmp * delKInv; % Hi 2.4 -> Ha 3.2.5
                    EL_star = ELv + 4.0 * tmp * tmp * delKInv; % Hi 2.4 -> Ha 3.2.5
                    n_star = EL_star + 2.0 * l_star * nuL_star;
                end
            end

            % now calculating E and nu
            C11_star = K_star + mu_star;
            lambdaC12_star = K_star - mu_star;
            Cnormal = [C11_star, lambdaC12_star, l_star; lambdaC12_star, C11_star, l_star; l_star, l_star, n_star];
            Dnormal_BK = inv(Cnormal);
            E_star = 1.0 / Dnormal_BK(1, 1);
            nu_star = -E_star * Dnormal_BK(1, 2);
            K3D_star = 1.0 / sum(sum(Dnormal_BK));
            if (h.dbgPrint)
                EL_star_fromD = 1.0 / Dnormal_BK(3, 3)
                EL_star
                del_EL_star = EL_star_fromD - EL_star
                nuL_star_fromD = -EL_star_fromD * Dnormal_BK(1, 3);
                nuL_star
                del_nuL_star = nuL_star_fromD - nuL_star
            end
            K_mu_E_nu_lambdaC12_C11_K3D_BK = zeros(1, 7);
            K_mu_E_nu_lambdaC12_C11_K3D_BK(1) = K_star;
            K_mu_E_nu_lambdaC12_C11_K3D_BK(2) = mu_star;
            K_mu_E_nu_lambdaC12_C11_K3D_BK(3) = E_star;
            K_mu_E_nu_lambdaC12_C11_K3D_BK(4) = nu_star;
            K_mu_E_nu_lambdaC12_C11_K3D_BK(5) = lambdaC12_star;
            K_mu_E_nu_lambdaC12_C11_K3D_BK(6) = C11_star;
            K_mu_E_nu_lambdaC12_C11_K3D_BK(7) = K3D_star;

            muL_cLzn_czl_EL_nuL_dzmnuL_BK = zeros(1, 6);
            muL_cLzn_czl_EL_nuL_dzmnuL_BK(1) = muL_star;
            muL_cLzn_czl_EL_nuL_dzmnuL_BK(2) = n_star;
            muL_cLzn_czl_EL_nuL_dzmnuL_BK(3) = l_star;
            muL_cLzn_czl_EL_nuL_dzmnuL_BK(4) = EL_star;
            muL_cLzn_czl_EL_nuL_dzmnuL_BK(5) = nuL_star;
            muL_cLzn_czl_EL_nuL_dzmnuL_BK(6) = -nuL_star;
            
            AKs(2) = (K_star - Km) / (Ki - Km);
            AKs(1) = (1 - AKs(2)) / vm;
            AKs(2) = AKs(2) / vi;
            Amus(2) = (mu_star - mum) / (mui - mum);
            Amus(1) = (1 - Amus(2)) / vm;
            Amus(2) = Amus(2) / vi;
            AmuLs(2) = (muL_star - muLm) / (muLi - muLm);
            AmuLs(1) = (1 - AmuLs(2)) / vm;
            AmuLs(2) = AmuLs(2) / vi;
            
            [ho, pjos] = h.Compute_thermomechAfterKmumuLStar(hasThermal_abcd, pjs, fs, AKs, K_star, Amus, mu_star, AmuLs, muL_star, isSelfConsistent);
            % I want to make sure previously computed Dnormal,
            % K_mu_E_nu_lambdaC12_C11_K3D, muL_cLzn_czl_EL_nuL_dzmnuL are
            % restored
            ho.K_mu_E_nu_lambdaC12_C11_K3D = K_mu_E_nu_lambdaC12_C11_K3D_BK;
            ho.muL_cLzn_czl_EL_nuL_dzmnuL = muL_cLzn_czl_EL_nuL_dzmnuL_BK;
            ho.Dnormal = Dnormal_BK;

            doCorrection = 1;
            HCL_num = pjos{1}.HCL_num;
            if (HCL_num > 0)
                ho.HCL_kappa = zeros(1, HCL_num);
                A_HCLs = zeros(HCL_num, num_mat);
                ps = zeros(1, num_mat);
                for HCL_i = 1:HCL_num
                    for j = 1:num_mat
                        ps(j) = pjos{j}.HCL_kappa(HCL_i);
                    end
                    [ho.HCL_kappa(HCL_i), As] = Homogenize_2ndOrderTen_Isotropic_base(ps, fs, mode, doCorrection);
                    for j = 1:num_mat
                        A_HCLs(HCL_i, j) = As(j);
                    end
                end
                [ho, pjos] = ho.Compute_HCL_After_HCL_star(pjos, fs, A_HCLs, ho.HCL_kappa, isSelfConsistent);
            end
        end
    end
end
 