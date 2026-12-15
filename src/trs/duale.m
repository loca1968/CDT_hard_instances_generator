function v = duale(Q, c, H, h, l)
% value of the Lagrangian dual at lambda: min_{||x||<=1} f(x) + l*h1(x)
x = trs_global(Q + l*H, c - 2*l*(H*h));
v = x'*(Q + l*H)*x + (c - 2*l*(H*h))'*x + l*(h'*H*h - 1);
end

% =========================================================================
