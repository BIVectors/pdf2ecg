%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  
%
% *** compare_pdfxml_script.m -- Process a folder of PDFs and compare to paried XMLs
%
% Copyright 2026: Jonathan W. Waks
% Source code available at: https://github.com/BIVectors/pdf2ecg
% Contact: braveheart.ecg@gmail.com
% 
% pdf2ecg is free software: you can redistribute it and/or modify it under the terms of the GNU 
% General Public License as published by the Free Software Foundation, either version 3 of the License, 
% or (at your option) any later version.
%
% pdf2ecg is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; 
% without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. 
% See the GNU General Public License for more details.
% 
% You should have received a copy of the GNU General Public License along with this program. 
% If not, see <https://www.gnu.org/licenses/>.
%
% This software is for research purposes only and is not intended to diagnose or treat any disease.
%
%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  
%
%   Usage: Update 'pdfdir' and 'xmldir' with the directories that contain the pdf and xml files.  
%          The basenames must be the same! (eg ecg123.pdf and ecg12.xml)
%
%          Change 'leadMode' to either 'calcleads' or 'pdfleads'
%           
%          Add a value to 'saveStr' so you can identify the output file
%
%          Run this script.  A .mat file is saved in the pdf directory
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear
clc

% This script assumes that the basenames of the XML and PDF files are the
% same; eg ecg123.xml and ecg123.pdf.

% Directories
xmlDir = 'H:\Digitization Database\matched\matched_xmls';
pdfDir = 'H:\Digitization Database\matched\renamed_pdfs 4x3_0rhythm 20 mm';

% Define dimensions
numLeads = 12;
numRhythm = 3;      % This may change based on format, but leave as 3 here!

% Lead Mode: 'pdfleads' or 'calcleads'
leadMode = 'calcleads';

% Save string to name file
saveStr = '4x3_0test20';

% Folder file structure 
% Get a list of PDF filenames
file_list_struct = dir(fullfile(pdfDir, '*.pdf'));
name_list_struct = {file_list_struct.name}';
numFiles = numel(name_list_struct);

% Pre-allocate data
results = cell(numFiles, 1);
all_errors = cell(numFiles, 1);

% Pre-allocate summary statistics (rows = files, columns = leads)
% Standard leads
all_MAE = zeros(numFiles, numLeads);                        % MAE
all_Maxerr = zeros(numFiles, numLeads);                     % Max error
all_RMSE = zeros(numFiles, numLeads);                       % RMSE
all_Bias = zeros(numFiles, numLeads);                       % Bias
all_Clip = zeros(numFiles, numLeads);                       % Per-lead clipping count from info.clipping
all_maxStream = zeros(numFiles, numLeads);                  % Max stream unit value
all_minStream = zeros(numFiles, numLeads);                  % Min stream unit value
all_Bitexact = zeros(numFiles, numLeads);                   % Is reconstruction bit-exact with XML data
all_W = zeros(numFiles, numLeads);                          % Residue width, W
all_numResidueClasses = zeros(numFiles, numLeads);          % Number of occupied residues
all_passW = zeros(numFiles, numLeads);                      % Pass the residue width test?
all_GCD = zeros(numFiles, numLeads);                        % GCD
all_passGCD = zeros(numFiles, numLeads);                    % Pass the GCD test?
all_numD = zeros(numFiles, numLeads);                       % Number of distinct differences used in the GCD test
all_passB = zeros(numFiles, numLeads);                      % Pass baseline test?
all_BOut = zeros(numFiles, numLeads);                       % Number of residues falling outside the expected window. Values > 0 fail
all_certified = zeros(numFiles, numLeads);                  % Pass waveform certification?

% Rhythm strips (if present)
all_MAE_Rhythm = zeros(numFiles, numRhythm);                 % MAE
all_Maxerr_Rhythm = zeros(numFiles, numRhythm);              % Max error
all_RMSE_Rhythm = zeros(numFiles, numRhythm);                % RMSE
all_Bias_Rhythm = zeros(numFiles, numRhythm);                % Bias
all_Clip_Rhythm = zeros(numFiles, numRhythm);                % Per-lead clipping count from info.clipping
all_maxStream_Rhythm = zeros(numFiles, numRhythm);           % Max stream unit value
all_minStream_Rhythm = zeros(numFiles, numRhythm);           % Min stream unit value
all_Bitexact_Rhythm = zeros(numFiles, numRhythm);            % Is reconstruction bit-exact with XML data
all_W_Rhythm = zeros(numFiles, numRhythm);                   % Residue width, W
all_numResidueClasses_Rhythm = zeros(numFiles, numRhythm);   % Number of occupied residues
all_passW_Rhythm = zeros(numFiles, numRhythm);               % Pass the residue width test?
all_GCD_Rhythm = zeros(numFiles, numRhythm);                 % GCD
all_passGCD_Rhythm = zeros(numFiles, numRhythm);             % Pass the GCD test?
all_numD_Rhythm = zeros(numFiles, numRhythm);                % Number of distinct differences used in the GCD test
all_passB_Rhythm = zeros(numFiles, numRhythm);               % Pass baseline test?
all_BOut_Rhythm = zeros(numFiles, numRhythm);                % Number of residues falling outside the expected window. Values > 0 fail
all_certified_Rhythm = zeros(numFiles, numRhythm);           % Pass waveform certification?

% Derived leads: true where the lead was derived from I and II ('calcleads') rather than read from 
% the PDF ('pdfleads').  Derived leads carry NaN for W/GCD/B tests because those tests check stream 
% units against the ADU encoding and a derived lead has no "stream", so they must be excluded from those 
% tests denominators, or the pass rates read low for a reason that is not a failure.  Certification of 
% the derived leads is inherited from leads I and II which are used to construct them.
all_derived = false(numFiles, numLeads);

% ECG-wide verdict from info.certified: 1 certified, 0 failed, NaN
% indeterminate (nothing failed, but at least one lead was untestable).
all_ECGcertified = nan(numFiles, 1);

% Lead names captured per-iteration since 'results' is a parfor temporary variable and can't be read 
% after the loop.
all_leadNames = cell(numFiles, 1);

% Which actual lead occupied the rhythm slot for each file.  R1 is a positional placeholder, not a lead name.
all_rhythmNames = cell(numFiles, 1);

% Loop through each file
parfor i = 1:numFiles
try
    % Pull basename out of the PDF and use that for the paired XML
    basename = name_list_struct{i}(1:end-4);
    xmlname  = strcat(basename, '.xml');

    % Generate filenames (adjust pattern as needed)
    pdfFile = fullfile(pdfDir, name_list_struct{i});
    xmlFile = fullfile(xmlDir, xmlname);

    % Compare PDF and XML files and store the results
    results = comparePDFXML_UK(xmlFile, pdfFile, leadMode);

    % Extract the 12x1 double arrays from the struct.
    % Transpose so they become 1x12 row vectors that fit into row i.
    all_MAE(i, :)  = results.mae';
    all_Maxerr(i, :) = results.maxerr';
    all_RMSE(i, :) = results.rmse';
    all_Bias(i, :) = results.bias';
    all_Bitexact(i,:) = results.bitexact;
    all_Clip(i, :) = results.clip';
    all_maxStream(i, :) = results.maxStreamUnits; 
    all_minStream(i, :) = results.minStreamUnits; 
    all_W(i, :) = results.W;
    all_passW(i, :) = results.passW;
    all_numResidueClasses(i,:) = results.numResidueClasses;
    all_passGCD(i, :) = results.passGCD;
    all_GCD(i, :) = results.GCD;
    all_numD(i, :) = results.numD;
    all_passB(i, :) = results.passB;
    all_BOut(i, :) = results.BOut;
    all_certified(i,:) = results.certified;
    
    all_derived(i,:) = results.derived;
    all_ECGcertified(i) = results.ECGcertified;
    
    if ~isempty(results.rhythmLeads)
        all_MAE_Rhythm(i, :) =  results.maeRhythm';
        all_Maxerr_Rhythm(i, :) = results.maxerrRhythm';
        all_RMSE_Rhythm(i, :) = results.rmseRhythm';
        all_Bias_Rhythm(i, :) = results.biasRhythm';
        all_Bitexact_Rhythm(i,:) = results.bitexactRhythm;
        all_Clip_Rhythm(i, :) = results.clipRhythm;
        all_W_Rhythm(i, :) = results.WRhythm;
        all_passW_Rhythm(i, :) = results.passWRhythm;
        all_numResidueClasses_Rhythm(i,:) = results.numResidueClassesRhythm;
        all_passGCD_Rhythm(i, :) = results.passGCDRhythm;
        all_GCD_Rhythm(i, :) = results.GCDRhythm;
        all_numD_Rhythm(i, :) = results.numDRhythm;
        all_passB_Rhythm(i, :) = results.passBRhythm;
        all_BOut_Rhythm(i, :) = results.BOutRhythm;
        all_certified_Rhythm(i,:) = results.certifiedRhythm;
        all_maxStream_Rhythm(i, :) = results.maxStreamUnitsRhythm; 
        all_minStream_Rhythm(i, :) = results.minStreamUnitsRhythm; 
    end

    % Lead names (same for every file in a standard 12-lead set, but
    % captured per-iteration so we can pull from a successful run).
    all_leadNames{i} = results.leads;
    
    % Rhythm strip identity for this file
    all_rhythmNames{i} = results.rhythmLeads;

catch ME
    all_errors{i} = struct( ...
        'index',   i, ...
        'file',    name_list_struct{i}, ...'
        'message', ME.message, ...
        'id',      ME.identifier, ...
        'line',    ME.stack(1).line, ...
        'fcn',     ME.stack(1).name);
end
end

firstGood = find(~cellfun(@isempty, all_leadNames), 1);
if isempty(firstGood)
    error('No files processed successfully -- cannot build summary table.');
end
LeadNames = all_leadNames{firstGood}(:);   % column vector
nRhy = numel(all_rhythmNames{firstGood});

% Cut Rhythm data down to correct dimension
if nRhy == 1
        all_MAE_Rhythm = all_MAE_Rhythm(:,1);
        all_Maxerr_Rhythm = all_Maxerr_Rhythm(:,1);
        all_RMSE_Rhythm = all_RMSE_Rhythm(:,1);
        all_Bias_Rhythm = all_Bias_Rhythm(:,1);
        all_Bitexact_Rhythm = all_Bitexact_Rhythm(:,1);
        all_Clip_Rhythm = all_Clip_Rhythm(:,1);
        all_W_Rhythm = all_W_Rhythm(:,1);
        all_passW_Rhythm = all_passW_Rhythm(:,1);
        all_numResidueClasses_Rhythm = all_numResidueClasses_Rhythm(:,1);
        all_passGCD_Rhythm = all_passGCD_Rhythm(:,1);
        all_GCD_Rhythm = all_GCD_Rhythm(:,1);
        all_numD_Rhythm = all_numD_Rhythm(:,1);
        all_passB_Rhythm = all_passB_Rhythm(:,1);
        all_BOut_Rhythm = all_BOut_Rhythm(:,1);
        all_certified_Rhythm = all_certified_Rhythm(:,1);
        all_maxStream_Rhythm = all_maxStream_Rhythm(:,1); 
        all_minStream_Rhythm = all_minStream_Rhythm(:,1); 
end

fprintf('Done! Processed %d Files\n\n', numFiles);

% Report any failures from the loop
failed = find(~cellfun(@isempty, all_errors));
if ~isempty(failed)
    fprintf('\n%d file(s) failed:\n', numel(failed));
    for k = 1:numel(failed)
        e = all_errors{failed(k)};
        fprintf('  [%d] %s  -->  %s (%s line %d)\n', e.index, e.file, e.message, e.fcn, e.line);
    end
else
    fprintf('\nAll %d files processed successfully.\n', numFiles);
end

% Logical mask of successful files -- use this to exclude failed rows
% (which still hold their preallocated zeros / NaNs) from summary stats.
ok = cellfun(@isempty, all_errors);

% Per-lead validity (nFiles x numLeads): a lead counts only if the file succeeded AND that specific 
% lead was not clipped.  'ok' is nFiles x 1 and expands across the columns automatically.  Exclusion 
% is PER LEAD, so a file with 2 clipped leads still contributes its other 10.  This is why N differs 
% between leads in the summary tables below
validLead = ok & (all_Clip == 0);
validLeadRhythm = ok & (all_Clip_Rhythm == 0);
assert(isequal(size(validLead), size(all_Clip)));
assert(isequal(size(validLeadRhythm), size(all_Clip_Rhythm)));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Set up summary statistics *per lead*

Maxerr_v  = all_Maxerr;   
Maxerr_v(~validLead) = NaN;

MAE_v  = all_MAE;   
MAE_v(~validLead) = NaN;

RMSE_v = all_RMSE;  
RMSE_v(~validLead) = NaN;

Bias_v = all_Bias;
Bias_v(~validLead) = NaN;

W_v = all_W;  
W_v(~validLead) = NaN;

passW_v = all_passW;  
passW_v(~validLead) = NaN;

numResidueClasses_v = all_numResidueClasses;
numResidueClasses_v(~validLead) = NaN;

passGCD_v = all_passGCD;  
passGCD_v(~validLead) = NaN;

numD_v = all_numD;  
numD_v(~validLead) = NaN;

GCD_v = all_GCD;  
GCD_v(~validLead) = NaN;

passB_v = all_passB;  
passB_v(~validLead) = NaN;

BOut_v = all_BOut;  
BOut_v(~validLead) = NaN;

certified_v = all_certified;  
certified_v(~validLead) = NaN;

summary_Maxerr = mean(Maxerr_v, 1, 'omitnan');
summary_Std_Maxerr  = std( Maxerr_v, 0, 1, 'omitnan');

summary_Mean_MAE = mean(MAE_v, 1, 'omitnan');
summary_Std_MAE  = std( MAE_v, 0, 1, 'omitnan');

summary_Mean_RMSE = mean(RMSE_v, 1, 'omitnan');
summary_Std_RMSE  = std( RMSE_v, 0, 1, 'omitnan');

summary_Mean_Bias = mean(Bias_v, 1, 'omitnan');
summary_Std_Bias  = std( Bias_v, 0, 1, 'omitnan');

minW = min(W_v, [],1);
maxW = max(W_v, [],1);
meanW = mean(W_v, 1, 'omitnan');
Std_W = std(W_v, 0, 1, 'omitnan');

minNumResidueClasses = min(numResidueClasses_v, [],1);
maxNumResidueClasses = max(numResidueClasses_v, [],1);
meanNumResidueClasses = mean(numResidueClasses_v, 1, 'omitnan');
Std_NumResidueClasses = std(numResidueClasses_v, 0, 1, 'omitnan');

min_passW = min(passW_v,[],1);

min_passGCD = min(passGCD_v,[],1);

min_passB = min(passB_v,[],1);

min_certified = min(certified_v,[],1);

min_numD = min(numD_v,[],1);
max_numD = max(numD_v,[],1);

% Per-lead sample size -- varies by lead since exclusion is per-lead
summary_N = sum(validLead, 1);

% Bit exact counts, only over valid (non-clipped, non-errored) leads
adcCounts = sum(all_Bitexact == 1 & validLead, 1);

% Certification counts
nCertified = sum(all_certified == 1 & validLead, 1);
nFailed = sum(all_certified == 0 & validLead, 1);
nIndeterminate = sum(isnan(all_certified) & validLead, 1);
assert(isequal(nCertified + nFailed + nIndeterminate, summary_N), 'Certification states do not partition the valid leads.');

% Per-test counts: each test gets its own denominator
% A test's denominator is the leads where it applied AND returned a verdict. Derived leads are excluded 
% (no stream to test); degenerate and gated leads are excluded (the test ran but returned no verdict).  
% Both gaps are counted separately so they are visible rather than silently shrinking the rate.

applicable = validLead & ~all_derived;

evalW = applicable & ~isnan(all_passW);
evalGCD = applicable & ~isnan(all_passGCD);
evalB = applicable & ~isnan(all_passB);

passWCounts = sum(all_passW == 1 & evalW,1);
passGCDCounts = sum(all_passGCD == 1 & evalGCD, 1);
passBCounts = sum(all_passB == 1 & evalB, 1);

nEvalW = sum(evalW, 1);
nEvalGCD = sum(evalGCD, 1);
nEvalB = sum(evalB, 1);
nDerived = sum(all_derived & validLead, 1);
certifiedCounts = nCertified;   % kept for the existing table column

summary_PctBitExact = 100 * adcCounts ./ summary_N;
summary_PctBitExact(summary_N == 0) = NaN;

% NaN diagnostics are "not evaluable", not "failed".  Track how many leads
% could not be scored so the pass counts above can be read against the
% right denominator if needed.
nNotEvaluableB = sum(isnan(all_passB) & validLead, 1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Build the lead summary table

SummaryUnclipped = table(LeadNames, ...
    summary_N', ...
    summary_Maxerr', summary_Std_Maxerr', ...
    summary_Mean_MAE', summary_Std_MAE', ...
    summary_Mean_RMSE', summary_Std_RMSE', ...
    summary_Mean_Bias', summary_Std_Bias', ...
    minW', maxW', meanW', Std_W', passWCounts', ...
    minNumResidueClasses', maxNumResidueClasses', meanNumResidueClasses', Std_NumResidueClasses', ...
    passGCDCounts', ...
    min_numD', max_numD', ...
    passBCounts', ...
    certifiedCounts', ...
    adcCounts', ...
    summary_PctBitExact', ...
    'VariableNames', {'Lead', ...
        'N', ...
        'Max_Err', 'StdDev_Max_Err', ...
        'Mean_MAE', 'StdDev_MAE', ...
        'Mean_RMSE', 'StdDev_RMSE', ...
        'Mean_Bias', 'StdDev_Bias', ...
        'Min_W','Max_W', 'Mean_W', 'StdDev_W', 'Pass_W', ...
        'Min_NResidues','Max_NResidues', 'Mean_NResidues', 'StdDev_NResidues', ...
        'Pass_GCD', ...
        'minD', 'maxD', ...
        'Pass B', ...
        'certifiedCounts',...
        'Bit_Exact_ADC', ...
        'Pct_Bit_Exact'});

fprintf('Summary of Results - UNCLIPPED LEADS:\n');
disp(SummaryUnclipped);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Rhythm strips

Maxerr_Rhythm_v  = all_Maxerr_Rhythm;   
Maxerr_Rhythm_v(~validLeadRhythm) = NaN;

MAE_Rhythm_v  = all_MAE_Rhythm;   
MAE_Rhythm_v(~validLeadRhythm) = NaN;

RMSE_Rhythm_v = all_RMSE_Rhythm;  
RMSE_Rhythm_v(~validLeadRhythm) = NaN;

Bias_Rhythm_v = all_Bias_Rhythm;
Bias_Rhythm_v(~validLeadRhythm) = NaN;

W_Rhythm_v = all_W_Rhythm;  
W_Rhythm_v(~validLeadRhythm) = NaN;

passW_Rhythm_v = all_passW_Rhythm;  
passW_Rhythm_v(~validLeadRhythm) = NaN;

numResidueClasses_Rhythm_v = all_numResidueClasses_Rhythm;
numResidueClasses_Rhythm_v(~validLeadRhythm) = NaN;

passGCD_Rhythm_v = all_passGCD_Rhythm;  
passGCD_Rhythm_v(~validLeadRhythm) = NaN;

numD_Rhythm_v = all_numD_Rhythm;  
numD_Rhythm_v(~validLeadRhythm) = NaN;

GCD_Rhythm_v = all_GCD_Rhythm;  
GCD_Rhythm_v(~validLeadRhythm) = NaN;

passB_Rhythm_v = all_passB_Rhythm;  
passB_Rhythm_v(~validLeadRhythm) = NaN;

BOut_Rhythm_v = all_BOut_Rhythm;  
BOut_Rhythm_v(~validLeadRhythm) = NaN;

certified_Rhythm_v = all_certified_Rhythm;  
certified_Rhythm_v(~validLeadRhythm) = NaN;

summary_Maxerr_Rhythm = mean(Maxerr_Rhythm_v, 1, 'omitnan');
summary_Std_Maxerr_Rhythm  = std(Maxerr_Rhythm_v, 0, 1, 'omitnan');

summary_Mean_MAE_Rhythm = mean(MAE_Rhythm_v, 1, 'omitnan');
summary_Std_MAE_Rhythm  = std(MAE_Rhythm_v, 0, 1, 'omitnan');

summary_Mean_RMSE_Rhythm = mean(RMSE_Rhythm_v, 1, 'omitnan');
summary_Std_RMSE_Rhythm  = std(RMSE_Rhythm_v, 0, 1, 'omitnan');

summary_Mean_Bias_Rhythm = mean(Bias_Rhythm_v, 1, 'omitnan');
summary_Std_Bias_Rhythm  = std(Bias_Rhythm_v, 0, 1, 'omitnan');

minW_Rhythm = min(W_Rhythm_v, [],1);
maxW_Rhythm = max(W_Rhythm_v, [],1);
meanW_Rhythm = mean(W_Rhythm_v, 1, 'omitnan');
Std_W_Rhythm = std(W_Rhythm_v, 0, 1, 'omitnan');

minNumResidueClasses_Rhythm = min(numResidueClasses_Rhythm_v, [],1);
maxNumResidueClasses_Rhythm = max(numResidueClasses_Rhythm_v, [],1);
meanNumResidueClasses_Rhythm = mean(numResidueClasses_Rhythm_v, 1, 'omitnan');
Std_NumResidueClasses_Rhythm = std(numResidueClasses_Rhythm_v, 0, 1, 'omitnan');

min_passW_Rhythm = min(passW_Rhythm_v,[],1);

min_passGCD_Rhythm = min(passGCD_Rhythm_v,[],1);

min_passB_Rhythm = min(passB_Rhythm_v,[],1);

min_certified_Rhythm = min(certified_Rhythm_v,[],1);

min_numD_Rhythm = min(numD_Rhythm_v,[],1);
max_numD_Rhythm = max(numD_Rhythm_v,[],1);

% Per-lead sample size -- varies by lead since exclusion is per-lead
summary_NRhythm = sum(validLeadRhythm, 1);

% Bit exact counts, only over valid (non-clipped, non-errored) strips
adcCounts_Rhythm = sum(all_Bitexact_Rhythm == 1 & validLeadRhythm, 1);
passWCounts_Rhythm = sum(all_passW_Rhythm == 1 & validLeadRhythm, 1);
passGCDCounts_Rhythm = sum(all_passGCD_Rhythm == 1 & validLeadRhythm, 1);
passBCounts_Rhythm = sum(all_passB_Rhythm == 1 & validLeadRhythm, 1);
certifiedCounts_Rhythm = sum(all_certified_Rhythm == 1 & validLeadRhythm, 1);

summary_PctBitExact_Rhythm = 100 * adcCounts_Rhythm ./ summary_NRhythm;
summary_PctBitExact_Rhythm(summary_NRhythm == 0) = NaN;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Build the rhythm summary table

if nRhy == 3
    LeadNamesRhythm = {'R1','R2','R3'};
elseif nRhy == 1
    LeadNamesRhythm = {'R1'};
else
    LeadNamesRhythm = [];
end

if nRhy > 0
    SummaryRhythmUnclipped = table(LeadNamesRhythm', ...
        summary_NRhythm', ...
        summary_Maxerr_Rhythm', summary_Std_Maxerr_Rhythm', ...
        summary_Mean_MAE_Rhythm', summary_Std_MAE_Rhythm', ...
        summary_Mean_RMSE_Rhythm', summary_Std_RMSE_Rhythm', ...
        summary_Mean_Bias_Rhythm', summary_Std_Bias_Rhythm', ...
        minW_Rhythm', maxW_Rhythm', meanW_Rhythm', Std_W_Rhythm', passWCounts_Rhythm', ...
        minNumResidueClasses_Rhythm', maxNumResidueClasses_Rhythm', meanNumResidueClasses_Rhythm', Std_NumResidueClasses_Rhythm', ...
        passGCDCounts_Rhythm', ...
        min_numD_Rhythm', max_numD_Rhythm', ...
        passBCounts_Rhythm', ...
        certifiedCounts_Rhythm', ...
        adcCounts_Rhythm', ...
        summary_PctBitExact_Rhythm', ...
        'VariableNames', {'RhythmStrip', ...
            'N', ...
            'Max_Err', 'StdDev_Max_Err', ...
            'Mean_MAE', 'StdDev_MAE', ...
            'Mean_RMSE', 'StdDev_RMSE', ...
            'Mean_Bias', 'StdDev_Bias', ...
            'Min_W','Max_W', 'Mean_W', 'StdDev_W', 'Pass_W', ...
            'Min_NResidues','Max_NResidues', 'Mean_NResidues', 'StdDev_NResidues', ...
            'Pass_GCD', ...
            'minD', 'maxD', ...
            'Pass B', ...
            'certifiedCounts',...
            'Bit_Exact_ADC', ...
            'Pct_Bit_Exact'});
    
    fprintf('Summary of Rhythm Results - UNCLIPPED LEADS:\n');
    disp(SummaryRhythmUnclipped);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% ECG-level certification -- reported over UNCLIPPED ECGs only

% Note this is stricter than the per-lead reporting, which excludes clipping PER LEAD: 
% an ECG with one clipped lead still contributes its other leads to the per-lead stats but is 
% out of this pool entirely.  The two denominators are therefore not comparable.
% Rhythm strips are treated as leads here: clipping on a strip excludes the ECG, and a strip's 
% certification counts toward the record.  Someone may want to use the rhythm data, so it has to
% meet the same bar.  Note this makes the pool smaller for rhythm-carrying formats as more leads 
% means more chances to be excluded, so pool sizes are not comparable across formats.

nProcessed = sum(ok);

anyClip  = any([all_Clip all_Clip_Rhythm] > 0, 2);
certPool = ok & ~anyClip;

nECGcert  = sum(all_ECGcertified == 1 & certPool);
nECGfail  = sum(all_ECGcertified == 0  & certPool);
nECGindet = sum(isnan(all_ECGcertified) & certPool);
nECGclip  = sum(ok & anyClip);

assert(nECGcert + nECGfail + nECGindet == sum(certPool), 'ECG certification states do not partition the unclipped records.');

fprintf('\nECG-level certification (unclipped ECGs only)\n');
fprintf('Certified          : %d\n', nECGcert);
fprintf('Failed             : %d\n', nECGfail);
fprintf('Indeterminate      : %d\n', nECGindet);
fprintf('Pool (no clipping) : %d\n', sum(certPool));
fprintf('Excluded (clipped) : %d\n', nECGclip);
fprintf('Processed          : %d\n', nProcessed);

% Indeterminate means nothing failed but a lead was untestable which means a disconnected lead.  
% List filenames so they can be checked.
if nECGindet > 0
    fprintf('\nIndeterminate ECGs (untestable lead, not clipped):\n');
    disp(name_list_struct(isnan(all_ECGcertified) & certPool));
end

% A failure on an unclipped record is a real certification failure.
if nECGfail > 0
    fprintf('\nFailed ECGs (unclipped):\n');
    disp(name_list_struct(all_ECGcertified == 0 & certPool));
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Clipping Summary

% Masked by 'ok' only -- NOT by validLead.  validLead already excludes
% clipped leads, so using it here would count zero clipping by construction.

nFilesClipped_perLead = sum(all_Clip(ok, :) > 0, 1);
totalClipSamples_perLead = sum(all_Clip(ok, :),      1);
nFilesClippedR_perStrip = sum(all_Clip_Rhythm(ok, :) > 0, 1);
totalClipSamplesR_perStrip = sum(all_Clip_Rhythm(ok, :),     1);

if nRhy > 0
    ClipSummary = table( ...
        [LeadNames(:); LeadNamesRhythm(:)], ...
        [nFilesClipped_perLead(:);    nFilesClippedR_perStrip(:)], ...
        [totalClipSamples_perLead(:); totalClipSamplesR_perStrip(:)], ...
        100 * [nFilesClipped_perLead(:); nFilesClippedR_perStrip(:)] ./ nProcessed, ...
        'VariableNames', {'Lead', 'nECGsClipped', 'nClippedSamples', 'PctECGsClipped'});
else 
    ClipSummary = table( ...
        [LeadNames(:)], ...
        [nFilesClipped_perLead(:)], ...
        [totalClipSamples_perLead(:)], ...
        100 * [nFilesClipped_perLead(:)] ./ nProcessed, ...
        'VariableNames', {'Lead', 'nECGsClipped', 'nClippedSamples', 'PctECGsClipped'});
end

fprintf('\n\nClipping by lead\n');
disp(ClipSummary);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Build the clipping summary table

clipLead = ok & (all_Clip ~= 0);

Maxerr_c = all_Maxerr;  
Maxerr_c(~clipLead) = NaN;

MAE_c    = all_MAE;     
MAE_c(~clipLead) = NaN;

RMSE_c   = all_RMSE;    
RMSE_c(~clipLead) = NaN;

Bias_c   = all_Bias;
Bias_c(~clipLead) = NaN;

clip_Maxerr = mean(Maxerr_c, 1, 'omitnan');
clip_Std_Maxerr = std( Maxerr_c, 0, 1, 'omitnan');

clip_Mean_MAE = mean(MAE_c, 1, 'omitnan');
clip_Std_MAE = std( MAE_c, 0, 1, 'omitnan');

clip_Mean_RMSE = mean(RMSE_c, 1, 'omitnan');
clip_Std_RMSE = std( RMSE_c, 0, 1, 'omitnan');

clip_Mean_Bias = mean(Bias_c, 1, 'omitnan');
clip_Std_Bias = std( Bias_c, 0, 1, 'omitnan');

clip_N = sum(clipLead, 1);

clip_adcCounts   = sum(all_Bitexact == 1 & clipLead, 1);
clip_PctBitExact = 100 * clip_adcCounts ./ clip_N;
clip_PctBitExact(clip_N == 0) = NaN;

SummaryClipped = table(LeadNames, ...
    clip_Maxerr',            clip_Std_Maxerr', ...
    clip_Mean_MAE',          clip_Std_MAE', ...
    clip_Mean_RMSE',         clip_Std_RMSE', ...
    clip_Mean_Bias',         clip_Std_Bias', ...
    clip_adcCounts',         clip_N',    clip_PctBitExact', ...
    'VariableNames', {'Lead', ...
        'Max_Err',       'StdDev_Max_Err', ...
        'Mean_MAE',      'StdDev_MAE', ...
        'Mean_RMSE',     'StdDev_RMSE', ...
        'Mean_Bias',     'StdDev_Bias', .....
        'Bit_Exact_ADC', 'N', 'Pct_Bit_Exact'});

fprintf('Summary of Clipped leads\n');
disp(SummaryClipped);

assert(isequal(clip_N + summary_N, repmat(nProcessed, 1, numLeads)));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Overall totals
fullClip = [all_Clip(ok, :) all_Clip_Rhythm(ok, :)];   

nClippedECGs   = sum(any(fullClip > 0, 2));
nClippedMain   = sum(any(all_Clip(ok, :)       > 0, 2));
nClippedRhythm = sum(any(all_Clip_Rhythm(ok, :) > 0, 2));

fprintf('\n--- Data Summary ---\n');
fprintf('ECGs found (XML):             %d\n', numFiles);
fprintf('ECGs processed OK:            %d\n', nProcessed);
fprintf('ECGs failed:                  %d\n', sum(~ok));
fprintf('ECGs with any clipping:       %d  (%.2f%% of processed)\n', ...
        nClippedECGs, 100*nClippedECGs/nProcessed);
fprintf(' clipped on a main lead:      %d\n', nClippedMain);
fprintf(' clipped on the rhythm strip: %d\n', nClippedRhythm);
fprintf('ECGs with no clipping at all: %d\n', nProcessed - nClippedECGs);
fprintf('Total clipped samples:        %d\n', sum(fullClip(:)));
fprintf('(main-lead + rhythm counts overlap; %d is the unique ECG count)\n', ...
        nClippedECGs);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Clear rhythm data for 12x1 or 3x4_0 so dont accidently include 0s when combine runs
if nRhy == 0
    clear all_MAE_Rhythm ...
    all_Maxerr_Rhythm ...
    all_RMSE_Rhythm ...
    all_Bias_Rhythm ...
    all_Bitexact_Rhythm ...
    all_Clip_Rhythm ...
    all_W_Rhythm ...
    all_passW_Rhythm ...
    all_numResidueClasses_Rhythm ...
    all_passGCD_Rhythm ...
    all_GCD_Rhythm ...
    all_numD_Rhythm ...
    all_passB_Rhythm ...
    all_BOut_Rhythm ...
    all_certified_Rhythm ...
    all_maxStream_Rhythm ...
    all_minStream_Rhythm 
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Save
pathstr = strcat(leadMode,'_',saveStr,'.mat');
savestr = fullfile(pdfDir,pathstr);
save(savestr);

fprintf('\nSaved -> %s.mat\n', savestr);