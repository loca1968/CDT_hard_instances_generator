function searchgamma = sgamma(gamma, v, xstar, A, a, a0, eta)
zgamma = -(2*(A*v)' + a)';
s = v + eta*(xstar - v) + gamma*zgamma;
searchgamma = s'*A*s + a*s - a0 - 1e-11;
end
