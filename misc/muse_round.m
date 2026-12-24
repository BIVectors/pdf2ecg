function y = muse_round(x)
% MUSE's pre-encoding rounding augmented leads: half toward zero.
% Differs from MATLAB round() only on exact *.5 ties (which round toward 0).
    y = sign(x) .* ceil(abs(x) - 0.5);
end