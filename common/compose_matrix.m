function T = compose_matrix(P, A, b)
%COMPOSE_MATRIX  Substitute an affine map into a vector of monomials.
%
%   T = COMPOSE_MATRIX(P, A, b)
%
%   Let v(x) be the vector of monomials whose exponents are the rows of P.
%   This function returns the square matrix T with
%
%       v(A*x + b) = T * v(x)      for every x.
%
%   This writes h(f_u(x)) in terms of the coefficients of h. If
%   h(x) = c'*v(x), then h(A*x + b) = (T'*c)'*v(x), which is still linear in c
%   and can enter the SDP directly.
%
%   YALMIP can expand v(A*x + b) itself with monolist. The result is the same,
%   but it becomes slow at high degree (seconds per mode at degree 8, minutes
%   at degree 12), while T takes milliseconds. YALMIP's recovermonoms must not
%   be used for this: on an affine argument it returns wrong monomials without
%   a warning.
%
%   Inputs
%     P   s-by-n exponent matrix in the order of YALMIP's monpowers, that is,
%         P = monpowers(n, D). The degree does not decrease from row to row,
%         and the first row is zero (the constant). monolist(x, D) uses the
%         same order.
%     A   n-by-n matrix
%     b   n-by-1 vector
%
%   Output
%     T   s-by-s matrix. Row k holds the coefficients of (A*x + b)^P(k,:)
%         in the basis v(x).
%
%   Every monomial is a lower one times a single variable,
%   x^a = x^(a - e_i) * x_i, so row k is an earlier row multiplied by the
%   affine form A(i,:)*x + b(i). Which row is reached by raising one exponent
%   by one is computed once, before the rows are built.
%
%   Example
%       P = monpowers(2, 2);
%       T = compose_matrix(P, [1 2; 0 1], [1; 0]);
%       x = randn(2,1);  y = [1 2; 0 1]*x + [1; 0];
%       norm(prod(y.'.^P, 2) - T*prod(x.'.^P, 2))   % about 1e-15

[s, n] = size(P);
if any(P(1, :)) || any(diff(sum(P, 2)) < 0)
    error('compose_matrix:order', ...
          'P must be in MONPOWERS order: first row zero, degrees non-decreasing.');
end
if ~isequal(size(A), [n n]) || numel(b) ~= n
    error('compose_matrix:size', 'A must be %d-by-%d and b %d-by-1.', n, n, n);
end
b = b(:);

% Lookup table from an exponent vector to its row in P. Each exponent vector
% is read as the digits of a number in base dmax + 1.
dmax        = max(sum(P, 2));
base        = dmax + 1;
digitWeight = base.^(0:n-1);
rowOf       = zeros(base^n, 1);
rowOf(P*digitWeight.' + 1) = 1:s;

% raised(t, j) is the row of P(t,:) + e_j, or 0 if that goes past degree dmax.
raised   = zeros(s, n);
canRaise = sum(P, 2) < dmax;
for j = 1:n
    Q       = P(canRaise, :);
    Q(:, j) = Q(:, j) + 1;
    raised(canRaise, j) = rowOf(Q*digitWeight.' + 1);
end

T = zeros(s, s);
T(1, 1) = 1;                                  % the constant monomial maps to itself
for k = 2:s
    a      = P(k, :);
    i      = find(a > 0, 1);                  % peel off one factor x_i
    aLower = a;  aLower(i) = aLower(i) - 1;
    lowerRow = T(rowOf(aLower*digitWeight.' + 1), :).';
    newRow   = b(i)*lowerRow;
    nz       = find(lowerRow);
    for j = 1:n
        if A(i, j) ~= 0
            newRow = newRow + A(i, j)*accumarray(raised(nz, j), lowerRow(nz), [s 1]);
        end
    end
    T(k, :) = newRow.';
end
end
