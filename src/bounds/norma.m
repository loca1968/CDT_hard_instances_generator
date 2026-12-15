function fnorm = norma(mu, Q, A, lambda, q, a, n)
I = eye(n);
b = (Q + lambda*A + mu*I) \ (-0.5*(q' + lambda*a'));
fnorm = norm(b) - 1;
end

% =========================================================================
