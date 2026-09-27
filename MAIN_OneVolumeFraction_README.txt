- Run the function below with vf, e.g., [0.6, 0.3, 0.1] for matrix, fiber, void
- configName_woExt refers to config/configName_woExt.txt
- Make sure matrix and fiber (xi = 1) are input properly. Void (xi = 2) have very low stiffness values, which I think is fine.
- C6x6s is indexed by 1 to 10. See i_* indices below. Each entry is a 6x6 stiffness matrix.
- D6x6s are compliance ones. hos, projs, etc have more information, but I think C6x6s and D6x6s are enough.
- Use MT, SC, Diff_epsilon for comparison with FEM results.
- DD_epsilon and DD_sigma can also be used, but they are inaccurate.

[C6x6s, D6x6s, hos, pjos, Cs, As, fs] = MAIN_OneVolumeFraction(vfs, configName_woExt)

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
