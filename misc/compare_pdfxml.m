%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  %%  
%
% *** compare_pdfxml.m -- Function to compare PDF to paried XML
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function results = comparePDFXML_UK(xmlFile, pdfFile, leadMode)

% Process PDF
[pdfSignals, info] = load_musepdf(pdfFile, leadMode,'adu','nowarnings');

% Process XML
[hz, Io, IIo, V1o, V2o, V3o, V4o, V5o, V6o, lpf, hpf]  = load_musexmlADC(xmlFile);

E.hz = hz;

% Rounded Augmented leads using MUSE rounding convention or use the unrounded values, 
% depending on if using 'pdfleads' or 'calcleads'
if strcmp(leadMode,'pdfleads')
    IIIo = muse_round(-Io + IIo);
    avFo = muse_round(IIo - (0.5*Io));
    avRo = muse_round((-0.5*Io - 0.5*IIo));
    avLo = muse_round(Io - (.5*IIo));
else
    IIIo = -Io + IIo;
    avFo = IIo - (0.5*Io);
    avRo = (-0.5*Io - 0.5*IIo);
    avLo = Io - (.5*IIo);
end

% Group XML data differently for rhythm strips
E.I = Io;
E.II = IIo;
E.III = IIIo;
E.aVR = avRo;
E.aVF = avFo;
E.aVL = avLo;
E.V1 = V1o;
E.V2 = V2o;
E.V3 = V3o;
E.V4 = V4o;
E.V5 = V5o;
E.V6 = V6o;

% Now cut the XML to the appropriate segments depending on the PDF layout
switch info.ecgFormat
    case '12LRhythm'
        nRhythmLeads = 0;

        I = Io;
        II = IIo;
        III = IIIo;
        avR = avRo;
        avF = avFo;
        avL = avLo;
        V1 = V1o;
        V2 = V2o;
        V3 = V3o;
        V4 = V4o;
        V5 = V5o;
        V6 = V6o;

    case '6x2'
        nRhythmLeads = 0;
        
        cutpts = [2500 5000];

        I = Io(1:cutpts(1));
        II = IIo(1:cutpts(1));
        III = IIIo(1:cutpts(1));
        avR = avRo(1:cutpts(1));
        avF = avFo(1:cutpts(1));
        avL = avLo(1:cutpts(1));
        V1 = V1o(cutpts(1)+1:cutpts(2));
        V2 = V2o(cutpts(1)+1:cutpts(2));
        V3 = V3o(cutpts(1)+1:cutpts(2));
        V4 = V4o(cutpts(1)+1:cutpts(2));
        V5 = V5o(cutpts(1)+1:cutpts(2));
        V6 = V6o(cutpts(1)+1:cutpts(2));

    case '3x4+3'
        nRhythmLeads = 3;

        cutpts = [1250 2500 3750 5000];

        I = Io(1:cutpts(1));
        II = IIo(1:cutpts(1));
        III = IIIo(1:cutpts(1));    
        avR = avRo(cutpts(1)+1:cutpts(2));
        avF = avFo(cutpts(1)+1:cutpts(2));
        avL = avLo(cutpts(1)+1:cutpts(2)); 
        V1 = V1o(cutpts(2)+1:cutpts(3));
        V2 = V2o(cutpts(2)+1:cutpts(3));
        V3 = V3o(cutpts(2)+1:cutpts(3));   
        V4 = V4o(cutpts(3)+1:cutpts(4));
        V5 = V5o(cutpts(3)+1:cutpts(4));
        V6 = V6o(cutpts(3)+1:cutpts(4));

    case '3x4+1'
        nRhythmLeads = 1;

        cutpts = [1250 2500 3750 5000];

        I = Io(1:cutpts(1));
        II = IIo(1:cutpts(1));
        III = IIIo(1:cutpts(1));    
        avR = avRo(cutpts(1)+1:cutpts(2));
        avF = avFo(cutpts(1)+1:cutpts(2));
        avL = avLo(cutpts(1)+1:cutpts(2)); 
        V1 = V1o(cutpts(2)+1:cutpts(3));
        V2 = V2o(cutpts(2)+1:cutpts(3));
        V3 = V3o(cutpts(2)+1:cutpts(3));   
        V4 = V4o(cutpts(3)+1:cutpts(4));
        V5 = V5o(cutpts(3)+1:cutpts(4));
        V6 = V6o(cutpts(3)+1:cutpts(4));

    case '3x4+0'
        nRhythmLeads = 0;

        cutpts = [1250 2500 3750 5000];

        I = Io(1:cutpts(1));
        II = IIo(1:cutpts(1));
        III = IIIo(1:cutpts(1));    
        avR = avRo(cutpts(1)+1:cutpts(2));
        avF = avFo(cutpts(1)+1:cutpts(2));
        avL = avLo(cutpts(1)+1:cutpts(2)); 
        V1 = V1o(cutpts(2)+1:cutpts(3));
        V2 = V2o(cutpts(2)+1:cutpts(3));
        V3 = V3o(cutpts(2)+1:cutpts(3));   
        V4 = V4o(cutpts(3)+1:cutpts(4));
        V5 = V5o(cutpts(3)+1:cutpts(4));
        V6 = V6o(cutpts(3)+1:cutpts(4));

    otherwise
        error('PDF layout not supported')

end

truth = struct('I',  I(:),  'II',  II(:),  'III', III(:), ...
               'aVR', avR(:), 'aVL', avL(:), 'aVF', avF(:), ...
               'V1', V1(:), 'V2', V2(:), 'V3', V3(:), ...
               'V4', V4(:), 'V5', V5(:), 'V6', V6(:));

leads = {'I','II','III','aVR','aVL','aVF','V1','V2','V3','V4','V5','V6'};
nLeads = numel(leads);

% Rhythm strip truth:
if nRhythmLeads == 3
    rfn = fieldnames(pdfSignals.rhythm);
    rhythmTruth = struct(rfn{1},  E.(rfn{1})(:), rfn{2},  E.(rfn{2})(:), rfn{3},  E.(rfn{3})(:));
    rhythmLeads = fieldnames(pdfSignals.rhythm);
    nRhythmLeads = numel(rhythmLeads);
elseif nRhythmLeads == 1
    rfn = fieldnames(pdfSignals.rhythm);
    rhythmTruth = struct(rfn{1},  E.(rfn{1})(:));
    rhythmLeads = fieldnames(pdfSignals.rhythm);
    nRhythmLeads = numel(rhythmLeads);
else 
    nRhythmLeads = 0;
end

% Pre-allocate outputs
MAE = nan(1, nLeads);                        % MAE
Maxerr = nan(1, nLeads);                     % Max error
RMSE = nan(1, nLeads);                       % RMSE
Bias = nan(1, nLeads);                       % Bias
Clip = nan(1, nLeads);                       % Per-lead clipping count from info.clipping
maxStream = nan(1, nLeads);                  % Max stream unit value
minStream = nan(1, nLeads);                  % Min stream unit value
Bitexact = nan(1, nLeads);                   % Is reconstruction bit-exact with XML data
W = nan(1, nLeads);                          % Residue width, W
numResidueClasses = nan(1, nLeads);          % Number of occupied residues
passW = nan(1, nLeads);                      % Pass the residue width test?
GCD = nan(1, nLeads);                        % GCD
passGCD = nan(1, nLeads);                    % Pass the GCD test?
numD = nan(1, nLeads);                       % Number of distinct differences used in the GCD test
passB = nan(1, nLeads);                      % Pass baseline test?
BOut = nan(1, nLeads);                       % Number of residues falling outside the expected window. Values > 0 fail
certified = nan(1, nLeads);                  % Pass waveform certification?

derived   = nan(1,nLeads);                   % Derived leads 

if nRhythmLeads > 0
    % Rhythm strips (if present)
    MAE_Rhythm = nan(1, nRhythmLeads);                 % MAE
    Maxerr_Rhythm = nan(1, nRhythmLeads);              % Max error
    RMSE_Rhythm = nan(1, nRhythmLeads);                % RMSE
    Bias_Rhythm = nan(1, nRhythmLeads);                % Bias
    Clip_Rhythm = nan(1, nRhythmLeads);                % Per-lead clipping count from info.clipping
    maxStream_Rhythm = nan(1, nRhythmLeads);           % Max stream unit value
    minStream_Rhythm = nan(1, nRhythmLeads);           % Min stream unit value
    Bitexact_Rhythm = nan(1, nRhythmLeads);            % Is reconstruction bit-exact with XML data
    W_Rhythm = nan(1, nRhythmLeads);                   % Residue width, W
    numResidueClasses_Rhythm = nan(1, nRhythmLeads);   % Number of occupied residues
    passW_Rhythm = nan(1, nRhythmLeads);               % Pass the residue width test?
    GCD_Rhythm = nan(1, nRhythmLeads);                 % GCD
    passGCD_Rhythm = nan(1, nRhythmLeads);             % Pass the GCD test?
    numD_Rhythm = nan(1, nRhythmLeads);                % Number of distinct differences used in the GCD test
    passB_Rhythm = nan(1, nRhythmLeads);               % Pass baseline test?
    BOut_Rhythm = nan(1, nRhythmLeads);                % Number of residues falling outside the expected window. Values > 0 fail
    certified_Rhythm = nan(1, nRhythmLeads);           % Pass waveform certification?
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Compare lead by lead (not rhythm strips)
for k = 1:nLeads
    L = leads{k};
    g = truth.(L);
    p = pdfSignals.(L)(:);
    Clip(k) = info.clipping.(L);
    maxStream(k) = info.maxStreamUnits(k);
    minStream(k) = info.minStreamUnits(k);

    W(k) = info.diagnostics.W.(L);
    numResidueClasses(k) = info.diagnostics.numResidueClasses.(L);
    passW(k) = info.diagnostics.passW.(L);
    passGCD(k) = info.diagnostics.passGCD.(L);
    GCD(k) = info.diagnostics.GCD.(L);
    numD(k) = info.diagnostics.numD.(L);
    passB(k) = info.diagnostics.passB.(L);
    BOut(k)  = info.diagnostics.BOut.(L);
    certified(k) = info.diagnostics.certified.(L);

    % A lead is derived if load_musepdf stashed its original diagnostics under calcleadsOriginal before 
    % recalculating it.  Derived leads carry NaN for W/GCD/phi.  Those tests check stream units against 
    % the ADU encoding and a derived lead has no stream, so they must be excluded from those tests 
    % denominators 
    hasOriginal = isfield(info.diagnostics, 'calcleadsOriginal');
    derived(k) = hasOriginal &&  isfield(info.diagnostics.calcleadsOriginal.certified, L);

    % Truncate to common length since PDF doesnt always have exactly 2.5 sec in 3x4 format
    % (usually 1238 instead of 1250 samples to deal with lead switching)
    nUse = min(numel(g), numel(p)); 
    g = g(1:nUse);
    p = p(1:nUse);

    % Drop any NaN positions in either signal (shouldnt happen)
    valid = ~isnan(g) & ~isnan(p);
    g = g(valid);
    p = p(valid);
    nSamp(k) = numel(g);

    assert(numel(g) == numel(p), 'Length mismatch after NaN removal on lead %s (g=%d, p=%d).', L, numel(g), numel(p));

    % Metrics
    Maxerr(k)  = max(abs(p - g));
    RMSE(k)    = sqrt(mean((p - g).^2));
    Bias(k)    = mean(p - g);
    MAE(k)     = abs(mean(p - g));
    Bitexact(k) = isequal(p,g);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Compare RHYTHM lead by lead.  Won't run if nRhythmLeads == 0
for k = 1:nRhythmLeads
    L = rhythmLeads{k};
    g = rhythmTruth.(L);
    p = pdfSignals.rhythm.(L)(:);
    Clip_Rhythm(k) = info.clipping.rhythm.(L);
    maxStream_Rhythm(k) = info.maxStreamUnitsRhythm(k);
    minStream_Rhythm(k) = info.minStreamUnitsRhythm(k);
   
    % Drop any NaN positions in either signal
    valid = ~isnan(g) & ~isnan(p);
    g = g(valid);
    p = p(valid);
    nSampRhythm(k) = numel(g);

    assert(numel(g) == numel(p), 'Length mismatch after NaN removal on rhythm strip %s (g=%d, p=%d).', L, numel(g), numel(p));

    % Metrics
    RMSE_Rhythm(k)    = sqrt(mean((p - g).^2));
    Maxerr_Rhythm(k)  = max(abs(p - g));
    Bias_Rhythm(k)    = mean(p - g);
    MAE_Rhythm(k)     = abs(mean(p - g));
    Bitexact_Rhythm(k) = isequal(p, g);
    
    W_Rhythm(k) = info.diagnostics.rhythm.W.(L);
    numResidueClasses_Rhythm(k) = info.diagnostics.rhythm.numResidueClasses.(L);
    passW_Rhythm(k) = info.diagnostics.rhythm.passW.(L);
    passGCD_Rhythm(k) = info.diagnostics.rhythm.passGCD.(L);
    GCD_Rhythm(k) = info.diagnostics.rhythm.GCD.(L);
    numD_Rhythm(k) = info.diagnostics.rhythm.numD.(L);
    passB_Rhythm(k) = info.diagnostics.rhythm.passB.(L);
    BOut_Rhythm(k) = info.diagnostics.rhythm.BOut.(L);
    certified_Rhythm(k) = info.diagnostics.rhythm.certified.(L);
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Pack results

if nRhythmLeads > 0
results = struct( ...
    'leads', {leads}, ...
    'rhythmLeads', {rhythmLeads(:)'}, ...
    'maxerr', Maxerr,...
    'mae', MAE, ...
    'rmse', RMSE, ...
    'bias', Bias, ...
    'nSamples', nSamp, ...                              
    'clip', Clip, ...
    'bitexact', Bitexact,...
    'derived', derived, ...
    'W',  W, ...
    'passW', passW, ...
    'numResidueClasses', numResidueClasses, ...
    'passGCD', passGCD, ...
    'GCD', GCD, ...
    'numD', numD, ...
    'certified', certified, ...
    'BOut', BOut, ...
    'passB', passB, ...
    'maxStreamUnits', maxStream(:), ...
    'minStreamUnits', minStream(:), ...
    'maxStreamUnitsRhythm', maxStream_Rhythm(:), ...
    'minStreamUnitsRhythm', minStream_Rhythm(:), ...
    'maxerrRhythm', Maxerr_Rhythm,...
    'maeRhythm', MAE_Rhythm, ...
    'rmseRhythm', RMSE_Rhythm, ...
    'biasRhythm', Bias_Rhythm, ...
    'nSamplesRhythm', nSampRhythm, ...                              
    'bitexactRhythm', Bitexact_Rhythm, ...
    'clipRhythm', Clip_Rhythm, ...
    'WRhythm',  W_Rhythm, ...
    'numResidueClassesRhythm', numResidueClasses_Rhythm, ...
    'passWRhythm', passW_Rhythm, ...
    'passGCDRhythm', passGCD_Rhythm, ...
    'GCDRhythm', GCD_Rhythm, ...
    'numDRhythm', numD_Rhythm, ...
    'certifiedRhythm', certified_Rhythm, ...
    'BOutRhythm', BOut_Rhythm, ...
    'passBRhythm', passB_Rhythm, ...
    'ECGcertified', info.certified, ...
    'xmllpf', lpf, ...
    'xmlhpf', hpf, ...
    'info',     info);
else
    results = struct( ...
    'leads', {leads}, ...
    'rhythmLeads', [], ...
    'maxerr', Maxerr,...
    'mae', MAE, ...
    'rmse', RMSE, ...
    'bias', Bias, ...
    'nSamples', nSamp, ...                              
    'clip', Clip, ...
    'bitexact', Bitexact,...
    'derived', derived, ...
    'W',  W, ...
    'passW', passW, ...
    'numResidueClasses', numResidueClasses, ...
    'passGCD', passGCD, ...
    'GCD', GCD, ...
    'numD', numD, ...
    'certified', certified, ...
    'BOut', BOut, ...
    'passB', passB, ...
    'maxStreamUnits', maxStream(:), ...
    'minStreamUnits', minStream(:), ...
    'maxStreamUnitsRhythm', [], ...
    'minStreamUnitsRhythm', [], ...
    'maxerrRhythm', [],...
    'maeRhythm', [], ...
    'rmseRhythm', [], ...
    'biasRhythm', [], ...
    'nSamplesRhythm', [], ...                              
    'bitexactRhythm', [], ...
    'clipRhythm', [], ...
    'WRhythm',  [], ... 
    'numResidueClassesRhythm', [], ...
    'passWRhythm', [], ...
    'passGCDRhythm', [], ...
    'GCDRhythm', [], ...
    'numDRhythm', [], ...
    'certifiedRhythm', [], ...
    'BOutRhythm', [], ...
    'passBRhythm', [], ...
    'ECGcertified', info.certified, ...
    'xmllpf', lpf, ...
    'xmlhpf', hpf, ...
    'info',     info);
end