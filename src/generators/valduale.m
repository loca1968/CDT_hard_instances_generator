function v = valduale(Q, q, H, h, l, cost)
x = trs_pallina(Q + l*H, q - 2*l*(H*h));
v = x'*(Q + l*H)*x + (q - 2*l*(H*h))'*x + l*cost;
end

% =========================================================================
