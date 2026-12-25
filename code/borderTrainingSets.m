function sets = borderTrainingSets()
% Subjects for training and testing a border rater, and for TOME drawing
%
% Syntax:
%   sets = borderTrainingSets()
%
% Description:
%   The rater practises on NYU Retinotopy Dataset subjects, seeing the
%   NYU hand-drawn borders after saving each hemisphere, then draws a
%   blind test set before drawing TOME subjects. The test set is the 9
%   NYU subjects held out of the training of Benson et al.'s (2025)
%   NYU-retrained CNN ("fnyu"), so rater and CNN are scored on the same
%   brains. Practice is every other NYU subject, in listNYUSubjects
%   order.
%
% Inputs:
%   none
%
% Outputs:
%   sets                  - Struct with string column vectors:
%       practice            NYU subjects for practice with feedback
%       test                NYU subjects for the blind test
%       tome                TOME subjects (listRetinoSubjects)
%
% Examples:
%{
    s = borderTrainingSets();
    fprintf('%d practice, %d test, %d TOME\n', numel(s.practice), ...
        numel(s.test), numel(s.tome));
%}

sets.test = "sub-" + ["wlsubj116"; "wlsubj007"; "wlsubj104"; ...
    "wlsubj091"; "wlsubj094"; "wlsubj120"; "wlsubj046"; "wlsubj109"; ...
    "wlsubj019"];
all = listNYUSubjects();
sets.practice = all(~ismember(all, sets.test));
sets.tome = string(listRetinoSubjects());
sets.tome = sets.tome(:);

end
