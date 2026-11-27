function [x, k, err, X] = jacobi(A, b, x0, tol, maxit)
% JACOBI  Solve Ax = b with the Jacobi iterative method.
%   [x, k, err, X] = jacobi(A, b, x0, tol, maxit)
%   x   - approximate solution
%   k   - number of iterations performed
%   err - history of ||x^(k+1) - x^(k)||_inf
%   X   - all iterates, one column per iteration (column 1 = x0)

    if nargin < 4, tol = 1e-6; end
    if nargin < 5, maxit = 500; end

    n   = length(b);
    x   = x0(:);
    b   = b(:);
    err = zeros(maxit, 1);
    X   = zeros(n, maxit + 1);
    X(:, 1) = x;

    if any(diag(A) == 0)
        error('Zero on the diagonal: reorder the equations first.');
    end

    for k = 1:maxit
        xnew = zeros(n, 1);
        for i = 1:n
            idx = [1:i-1, i+1:n];
            xnew(i) = (b(i) - A(i, idx) * x(idx)) / A(i, i);
        end
        err(k) = norm(xnew - x, inf);
        x = xnew;
        X(:, k + 1) = x;
        if err(k) < tol
            err = err(1:k);
            X   = X(:, 1:k + 1);
            return
        end
    end
    err = err(1:k);
    X   = X(:, 1:k + 1);
    warning('Jacobi did not converge in %d iterations.', maxit);
end
