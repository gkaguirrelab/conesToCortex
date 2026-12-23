function pub = publishedCMF()
% Published human cortical magnification values used for comparison
%
% Syntax:
%   pub = publishedCMF()
%
% Description:
%   Collects published cortical magnification functions, visual-area
%   surface areas and polar-angle asymmetries, with their sources, so
%   that the comparison figures use one checked list. Linear CMFs (mm/deg)
%   are squared to give areal CMF (mm²/deg²), assuming isotropic
%   magnification, as Benson's tutorial does for Horton & Hoyt.
%   Values were checked against the papers' text (December 2026); those
%   read only from figures are marked approximate.
%
%   Eccentricity functions (areal, mm²/deg²; e in deg):
%     HortonHoyt1991     V1  (17.3/(e+0.75))^2
%                        Arch Ophthalmol 109:816. Plotted by Benson's
%                        tutorial and Benson et al. 2021/2022 as the
%                        reference; Benson 2022 (HCP, n=181) found the
%                        median V1 CMF "nearly identical" to it.
%     Dougherty2003      V1 (29.2/(e+3.67))^2, V2 (22.8/(e+2.54))^2,
%                        V3 (19.4/(e+2.69))^2. J Vis 3(10):1. Fit 2-12
%                        deg; e2 not robust (no data inside 2 deg).
%     DuncanBoynton2003  V1 (9.81*e^-0.83)^2. Neuron 38:659.
%     Qiu2006            V1 (13.48/e)^2. NeuroImage 31:125; rings
%                        1.6-13 deg.
%     HarveyDumoulin2011 V1 at 4 deg: 9.92 ± 2.49 mm²/deg² (areal).
%                        J Neurosci 31:13604.
%
%   Surface area, both hemispheres, 0-7 deg (mm²):
%     Benson2022         V1 2580 ± 440, V2 2470 ± 420, V3 2100 ± 340
%                        (mean ± SD; J Neurosci 42:8629, Table 2;
%                        hand-drawn boundaries, HCP 7T, n=181).
%     Himmelberg2023     adults V1 2129, V2 2067, V3 1680 (n=24;
%                        Nat Commun 14:1561).
%
%   V1 polar-angle asymmetries, 100*(a1-a2)/mean(a1,a2) of wedge
%   surface areas (HVA: horizontal vs vertical; VMA: lower vs upper):
%     Benson2021         ±10 deg wedges, 1-6 deg: HVA ~80, VMA ~80
%                        (approximate, from text/figures; eLife
%                        10:e67685; HCP, n=163).
%     Himmelberg2021     ±15 deg wedges, 1-8 deg: HVA ~65, VMA ~30
%                        (approximate; NeuroImage 244:118609; n=44).
%     Himmelberg2023     ±25 deg wedges, 1-7 deg, adults: HVA ~80,
%                        VMA 52 (Nat Commun 14:1561).
%
% Inputs:
%   none
%
% Optional key/value pairs:
%   none
%
% Outputs:
%   pub                   - Struct with fields cmf (struct array: name,
%                           area, fun, eccRange, citation), surfaceArea
%                           (table), asymmetry (table), point (struct
%                           array of single published values).
%
% Examples:
%{
    pub = publishedCMF();
    e = [1 2 4 8];
    disp(pub.cmf(1).fun(e))      % Horton & Hoyt at 1, 2, 4, 8 deg
%}

pub.cmf = struct( ...
    'name', {'Horton & Hoyt 1991', 'Dougherty 2003', 'Dougherty 2003', ...
             'Dougherty 2003', 'Duncan & Boynton 2003', 'Qiu 2006'}, ...
    'area', {'V1', 'V1', 'V2', 'V3', 'V1', 'V1'}, ...
    'fun', {@(e) (17.3 ./ (e + 0.75)).^2, ...
            @(e) (29.2 ./ (e + 3.67)).^2, ...
            @(e) (22.8 ./ (e + 2.54)).^2, ...
            @(e) (19.4 ./ (e + 2.69)).^2, ...
            @(e) (9.81 * e.^-0.83).^2, ...
            @(e) (13.48 ./ e).^2}, ...
    'eccRange', {[0.5 10], [2 12], [2 12], [2 12], [1.5 12], [1.6 13]}, ...
    'citation', {'Arch Ophthalmol 109:816', 'J Vis 3(10):1', ...
                 'J Vis 3(10):1', 'J Vis 3(10):1', 'Neuron 38:659', ...
                 'NeuroImage 31:125'});

pub.point = struct('name', 'Harvey & Dumoulin 2011', 'area', 'V1', ...
    'ecc', 4, 'cmf', 9.92, 'sd', 2.49, 'citation', 'J Neurosci 31:13604');

pub.surfaceArea = table( ...
    ["Benson 2022"; "Benson 2022"; "Benson 2022"; ...
     "Himmelberg 2023"; "Himmelberg 2023"; "Himmelberg 2023"], ...
    ["V1"; "V2"; "V3"; "V1"; "V2"; "V3"], ...
    [2580; 2470; 2100; 2129; 2067; 1680], ...
    [440; 420; 340; NaN; NaN; NaN], ...
    'VariableNames', {'source', 'area', 'mean_mm2', 'sd_mm2'});

pub.asymmetry = table( ...
    ["Benson 2021"; "Himmelberg 2021"; "Himmelberg 2023"], ...
    [10; 15; 25], ["1-6"; "1-8"; "1-7"], [80; 65; 80], [80; 30; 52], ...
    [true; true; false], ...
    'VariableNames', {'source', 'wedgeWidth', 'eccRange', 'HVA', 'VMA', ...
    'approximate'});

end
