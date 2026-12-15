function Cn = psd(S)
% EXPLICIT semidefiniteness constraint: an auxiliary symmetric sdpvar equal
% to the symmetric part of S is introduced and declared PSD, so that YALMIP
% cannot read the inequality entrywise.
m  = size(S,1);
%Y  = sdpvar(m, m, 'symmetric');
%Cn = [ Y == (S + S')/2, Y >= 0 ];

%Y  = sdpvar(m, m, 'symmetric');
Cn = [(S + S')/2 >= 0 ];
end
