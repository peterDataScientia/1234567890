function PAR = E2depICIpalbo_par
% (1).Diffusion rate of E2 
k_diff = 440.5767;
PAR(1) = k_diff;

% (2).Binding rate between non-specific binding and E2
kb_NSB = 670.077221606995;
PAR(2) = kb_NSB; 

% (3).Unbinding rate between non-specific binding and E2
kub_NSB = 1;
PAR(3) = kub_NSB; 

% (4).Volume of MCF7 cell
Vol_1cell = 8e-5;
PAR(4) = Vol_1cell;

% (5).Volume of media
Vol_media = 10;
PAR(5) = Vol_media;

% (6).Translation rate of ER
k_ER = 250.754135771064;
PAR(6) = k_ER; 

% (7).Degradation rate of ER
kd_ER = 0.1;
PAR(7) = kd_ER;  

% (8).Degradation rate of E2ER
kd_E2ER = 0.3;
PAR(8) = kd_E2ER; 

% (9).Binding rate between E2cell and ER
kb_E2ER = 55.1334549602415;
PAR(9) = kb_E2ER;

% (10).Unbinding rate between E2cell and ER
kub_E2ER = 1;
PAR(10) = kub_E2ER; 

% (11).Binding rate between ICI and ER
kb_ICIER = 0.286933159090006;
PAR(11) = kb_ICIER; 

% (12).Unbinding rate between ICI and ER
kub_ICIER = 1;
PAR(12) = kub_ICIER; 

% (13).Degradation rate of ICIER
kd_ICIER = 1.64866973218895;
PAR(13) = kd_ICIER; 

% (14).Translation rate of cyclinD1
k_cyclinD1 = 7.88692355876128;
PAR(14) = k_cyclinD1;

% (15).Degradation rate of cyclinD1
kd_cyclinD1 = 1.39;
PAR(15) = kd_cyclinD1; 

% (16).Increased cyclinD1 translation by E2ER
k_cyclinD1E2ER = 11.5392683641555;
PAR(16) = k_cyclinD1E2ER; 

% (17).Parameter 1 of cyclinD1 increased translation by E2ER
p_cyclinD1E2ER_1 = 1122.98782164853;
PAR(17) = p_cyclinD1E2ER_1; 

% (18).Parameter 2 of cyclinD1 increased translation by E2ER
p_cyclinD1E2ER_2 = 4.85021940559489;
PAR(18) = p_cyclinD1E2ER_2;

% (19).Binding rate between cyclinD1 and cdk46
kb_cyclinD1cdk46 = 28546.1776969728;
PAR(19) = kb_cyclinD1cdk46; 

% (20).Unbinding rate between cyclinD1 and cdk46
kub_cyclinD1cdk46 = 1;
PAR(20) = kub_cyclinD1cdk46; 

% (21).Generation rate of rescyclinD1palbo
k_rescyclinD1palbo = 0.0325901663884056;
PAR(21) = k_rescyclinD1palbo;

% (22).Parameter 1 of rescyclinD1palbo increased by palbo
p_rescyclinD1palbo_1 = 505.73;
PAR(22) = p_rescyclinD1palbo_1;

% (23).Parameter 2 of rescyclinD1palbo increased by palbo
p_rescyclinD1palbo_2 = 3;
PAR(23) = p_rescyclinD1palbo_2;

% (24).Degradation rate of rescyclinD1palbo
kd_rescyclinD1palbo = 0.00318155878917106;
PAR(24) = kd_rescyclinD1palbo;

% (25).Increase rate of cyclinD1 by rescyclinD1palbo
k_cyclinD1palbo = 26.6204350601407;
PAR(25) = k_cyclinD1palbo;

% (26).Parameter 1 of cyclinD1 increased by rescyclinD1palbo
p_cyclinD1palbo_1 = 7.09811694801940;
PAR(26) = p_cyclinD1palbo_1;

% (27).Parameter 2 of cyclinD1 increased by rescyclinD1palbo
p_cyclinD1palbo_2 = 0.905142141737010;
PAR(27) = p_cyclinD1palbo_2;

% (28).Translation rate of cdk46
k_cdk46 = 414.098607408899;
PAR(28) = k_cdk46;  

% (29).Degradation rate of cdk46
kd_cdk46 = 0.1155;
PAR(29) = kd_cdk46;

% (30).Binding rate between cdk46 and palbo
kb_cdk46palbo = 69.0718869730653;
PAR(30) = kb_cdk46palbo;

% (31).Unbinding rate between cdk46 and palbo
kub_cdk46palbo = 1;
PAR(31) = kub_cdk46palbo;

% (32).Binding rate between cdk46 and abema
kb_cdk46abema = 0.125010744502806;
PAR(32) = kb_cdk46abema;

% (33).Unbinding rate between cdk46 and abema
kub_cdk46abema = 1;
PAR(33) = kub_cdk46abema;

% (34).Degradation rate of cyclinD1cdk46
kd_cyclinD1cdk46 = 0.709587562512988;
PAR(34) = kd_cyclinD1cdk46;

% (35).Binding rate between cyclinD1cdk46 and palbo
kb_cyclinD1cdk46palbo = 0.0102245715063159;
PAR(35) = kb_cyclinD1cdk46palbo;

% (36).Unbinding rate between cyclinD1cdk46 and palbo
kub_cyclinD1cdk46palbo = 1;
PAR(36) = kub_cyclinD1cdk46palbo;

% (37).Binding rate between cyclinD1cdk46 and abema
kb_cyclinD1cdk46abema = 0.0184364763190509;
PAR(37) = kb_cyclinD1cdk46abema;

% (38).Unbinding rate between cyclinD1cdk46 and abema
kub_cyclinD1cdk46abema = 1;
PAR(38) = kub_cyclinD1cdk46abema;

% (39).Bindinding rate beteween cyclinD1cdk46 and p21
kb_cyclinD1cdk46p21 = 256.704328053853;
PAR(39) = kb_cyclinD1cdk46p21;

% (40).Unbinding rate between cyclinD1cdk46 and p21
kub_cyclinD1cdk46p21 = 1;
PAR(40) = kub_cyclinD1cdk46p21;

% (41).Degradation rate of cyclinD1cdk46p21
kd_cyclinD1cdk46p21 = 0.0626361153838135;
PAR(41) = kd_cyclinD1cdk46p21;

% (42).Binding rate between cyclinD1cdk46p21 and palbo
kb_cyclinD1cdk46p21palbo = 0.0632137264863883;
PAR(42) = kb_cyclinD1cdk46p21palbo;

% (43).Unbinding rate between cyclinD1cdk46p21 and palbo
kub_cyclinD1cdk46p21palbo = 1;
PAR(43) = kub_cyclinD1cdk46p21palbo;

% (44).Binding rate between cyclinD1cdk46p21 and abema
kb_cyclinD1cdk46p21abema = 0.0599992513656616;
PAR(44) = kb_cyclinD1cdk46p21abema;

% (45).Unbinding rate between cyclinD1cdk46p21 and abema
kub_cyclinD1cdk46p21abema = 1;
PAR(45) = kub_cyclinD1cdk46p21abema;

% (46).Binding rate between cyclinD1cdk46palbo and p21
kb_cyclinD1cdk46palbop21 = 0.00278854501760496;
PAR(46) = kb_cyclinD1cdk46palbop21;

% (47).Unbinding rate between cyclinD1cdk46palbo and p21
kub_cyclinD1cdk46palbop21 = 1;
PAR(47) = kub_cyclinD1cdk46palbop21;

% (48).Binding rate between cyclinD1cdk46abema and p21
kb_cyclinD1cdk46abemap21 = 0.00805103359652712;
PAR(48) = kb_cyclinD1cdk46abemap21;

% (49).Unbindng rate between cyclinD1cdk46abema and p21
kub_cyclinD1cdk46abemap21 = 1;
PAR(49) = kub_cyclinD1cdk46abemap21;

% (50).Degradation rate of cyclinD1cdk46palbo or cyclinD1cdk46abema
kd_cyclinD1cdk46palboabema = 0.2;
PAR(50) = kd_cyclinD1cdk46palboabema;

% (51).Translation rate of cMyc
k_cMyc = 3.10374302788757;
PAR(51) = k_cMyc;

% (52).Degradation rate of cMyc
kd_cMyc = 2.31;
PAR(52) = kd_cMyc;

% (53).Increased translation of cMyc by E2ER
k_cMycE2ER = 5.87617868899605;
PAR(53) = k_cMycE2ER;

% (54).Parameter 1 of cMyc increased translation by E2ER
p_cMycE2ER_1 = 1066.31052023781;
PAR(54) = p_cMycE2ER_1;

% (55).Parameter 2 of cMyc increased translation by E2ER
p_cMycE2ER_2 = 2.12596037849429;
PAR(55) = p_cMycE2ER_2; 

% (56).Increased translation of cMyc by ppRb
k_cMycppRb = 4224.72141656725;
PAR(56) = k_cMycppRb; 

% (57).Parameter 1 of cMyc increased translation by ppRb
p_cMycppRb_1 = 1.45894711956956;
PAR(57) = p_cMycppRb_1;

% (58).Parameter 2 of cMyc increased translation by ppRb
p_cMycppRb_2 = 6.39366982806369;
PAR(58) = p_cMycppRb_2; 

% (59).Translation rate of p21
k_p21 = 0.249083678374334;
PAR(59) = k_p21; 

% (60).Degradation rate of p21
kd_p21 = 1.39;
PAR(60) = kd_p21; 

% (61).Rate of p21 translation inhibited by cMyc
k_p21cMyc = 2.63831669549191;
PAR(61) = k_p21cMyc;

% (62).Parameter 1 of p21 inhibited translation by cMyc
p_p21cMyc_1 = 8.59653083386586;
PAR(62) = p_p21cMyc_1;

% (63).Parameter 2 of p21 inhibitied translation by cMyc
p_p21cMyc_2 = 1.77819742457251;
PAR(63) = p_p21cMyc_2; 

% (64).Translation rate of cyclinE
k_cyclinE = 0.251917395974253;
PAR(64) = k_cyclinE; 

% (65).Degradation rate of cyclinE
kd_cyclinE = 1.39;
PAR(65) = kd_cyclinE; 

% (66).Increased translation rate of cyclinE by E2ER
k_cyclinEE2ER = 5.30532390479347;
PAR(66) = k_cyclinEE2ER;

% (67).Parameter 1 of cyclinE increased translation by E2ER
p_cyclinEE2ER_1 = 1206.68319638995;
PAR(67) = p_cyclinEE2ER_1;

% (68).Parameter 2 of cyclinE increased translation by E2ER
p_cyclinEE2ER_2 = 12.3015866942609;
PAR(68) = p_cyclinEE2ER_2;

% (69).Binding rate between cyclinE and p21
kb_cyclinEp21 = 205.847314672942;
PAR(69) = kb_cyclinEp21; 

% (70).Unbinding rate between cyclinE and p21
kub_cyclinEp21 = 1;
PAR(70) = kub_cyclinEp21;

% (71).Translation rate of Rb
k_Rb = 2.46107549213425;
PAR(71) = k_Rb;  

% (72).Degradation rate of Rb
kd_Rb = 0.35;
PAR(72) = kd_Rb;  

% (73).Increased Rb translation by ppRb
k_RbppRb = 6184.65834303123;
PAR(73) = k_RbppRb; 

% (74).Parameter 1 of Rb increased translation by ppRb
p_RbppRb_1 = 1.84594491366927;
PAR(74) = p_RbppRb_1; 

% (75).Parameter 2 of Rb increased translation by ppRb
p_RbppRb_2 = 4.26564514792691;
PAR(75) = p_RbppRb_2; 

% (76).Phosphorylation rate of Rb by cyclinD1cdk46
k_RbcyclinD1cdk46 = 25.2515825958866;
PAR(76) = k_RbcyclinD1cdk46; 

% (77).Dephosphorylation rate of pRb
k_pRbdepho = 38.3795792815252;
PAR(77) = k_pRbdepho; 

% (78).Degradation rate of pRb
kd_pRb = 0.35;
PAR(78) = kd_pRb; 

% (79).Phosphorylation rate of pRb by cyclinE
k_pRbcyclinE = 16.6889418432249;
PAR(79) = k_pRbcyclinE;

% (80).Dephosphorylation rate of ppRb
k_ppRbdepho = 251.985307592915;
PAR(80) = k_ppRbdepho; 

% (81).Degradation rate of ppRb
kd_ppRb = 0.05;
PAR(81) = kd_ppRb;

% (82).Parameter 1 of cyclinD1cdk46 kinase activity
p_cyclinD1cdk46_1 = 1.24414278167715;
PAR(82) = p_cyclinD1cdk46_1;

% (83).Parameter 2 of cyclinD1cdk46 kinase activity
p_cyclinD1cdk46_2 = 0.0788412311325889;
PAR(83) = p_cyclinD1cdk46_2;

% (84).Parameter 1 of Rb phosphorylation by cyclinD1cdk46
p_cyclinD1cdk46Rb_1 = 0.410020328737764;
PAR(84) = p_cyclinD1cdk46Rb_1; 

% (85).Parameter 2 of Rb phosphorylation by cyclinD1cdk46
p_cyclinD1cdk46Rb_2 = 0.0906035899729291;
PAR(85) = p_cyclinD1cdk46Rb_2;

% (86).Parameter 1 of pRb dephosphorylation
p_pRb_1 = 44.2214408858730;
PAR(86) = p_pRb_1; 

% (87).Parameter 2 of pRb dephosphorylation
p_pRb_2 = 2.59086963749943;
PAR(87) = p_pRb_2; 

% (88).Parameter 1 of pRb phosphorylation by cyclinE
p_cyclinEpRb_1 = 7.44250678834624;
PAR(88) = p_cyclinEpRb_1; 

% (89).Parameter 2 of pRb phosphorylation by cyclinE
p_cyclinEpRb_2 = 6.15120405018116;
PAR(89) = p_cyclinEpRb_2; 

% (90).Parameter 1 of ppRb dephosphorylation
p_ppRb_1 = 10.2836404970175;
PAR(90) = p_ppRb_1; 

% (91).Parameter 2 of ppRb dephosphorylation
p_ppRb_2 = 1.50725735820864;
PAR(91) = p_ppRb_2; 

% (92).Basal proliferation rate
k_pro = 0.00114881056405265;
PAR(92) = k_pro; 

% (93).Proliferation rate increased by ppRb
k_proppRb = 2682.17771722184;
PAR(93) = k_proppRb; 

% (94).Parameter 1 of proliferation increased by ppRb
p_proppRb_1 = 1.64324736393692;
PAR(94) = p_proppRb_1;

% (95).Parameter 2 of proliferation increased by ppRb
p_proppRb_2 = 3.95022377695480;
PAR(95) = p_proppRb_2; 

% (96).Generation rate of respropalbo
k_respropalbo = 0.00292390788942067;
PAR(96) = k_respropalbo;

% (97).Parameter 1 of increasing rate of respropalbo by palbo
p_respropalbo_1 = 292.221109726808;
PAR(97) = p_respropalbo_1;

% (98).Parameter 2 of increasing rate of respropalbo by palbo
p_respropalbo_2 = 2.01827224128154;
PAR(98) = p_respropalbo_2;

% (99).Parameter of degradation rate of respropalbo
p_respropalbo_kd = 6.83385949186601;
PAR(99) = p_respropalbo_kd;

% (100).Degradation rate of respropalbo
kd_respropalbo = 0.0145000013076880;
PAR(100) = kd_respropalbo;

% (101).Rate of proliferation inhibited by respropalbo
k_propalbo = 6.44522476492823;
PAR(101) = k_propalbo;

% (102).Parameter 1 of proliferation inhibited by respropalbo
p_propalbo_1 = 2.36576105681014;
PAR(102) = p_propalbo_1;

% (103).Parameter 2 of proliferation inhibited by respropalbo
p_propalbo_2 = 0.870897509277317;
PAR(103) = p_propalbo_2;

% (104).Carrying capacity
k_carrying = 133.887356862107;
PAR(104) = k_carrying; 

% (105).Basal death rate
k_death = 0.00214784462364882;
PAR(105) = k_death;

% (106).Lysis rate of dead cell
k_lysis = 0.00264095134140940;
PAR(106) = k_lysis;

% (107).E2media in –E2 condition
E2dep = 1e-6;
PAR(107) = E2dep;

% (108).Percentage of dead cell at t=0
percentage_dead_t0 = 0.07;
PAR(108) = percentage_dead_t0;

PAR = PAR(:);

end