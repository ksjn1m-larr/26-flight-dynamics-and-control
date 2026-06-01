function [Vr, Wr] = realify_modal(V, W)
%REALIFY_MODAL  Replace complex conjugate column pairs with [Re(v), Im(v)].
%
%  [Vr, Wr] = realify_modal(V, W)
%
%  Scans columns left-to-right.  When column j and column j+1 are detected
%  as a conjugate pair (norm(V(:,j) - conj(V(:,j+1))) is small relative to
%  the column norm), they are replaced by Re(V(:,j)) and Im(V(:,j)).
%  Real columns are just stripped of any floating-point imaginary residual.
%
%  W is optional (pass [] or omit to skip).

[n, m] = size(V);
Vr = zeros(n, m);

if nargin < 2 || isempty(W)
    W  = [];
    Wr = [];
else
    Wr = zeros(size(W));
end

j = 1;
while j <= m
    col_norm = norm(V(:,j));
    is_pair  = (j < m) && ...
               (norm(V(:,j) - conj(V(:,j+1))) < 1e-6 * max(col_norm, 1e-14));

    if is_pair
        Vr(:, j)   = real(V(:, j));
        Vr(:, j+1) = imag(V(:, j));
        if ~isempty(W)
            Wr(:, j)   = real(W(:, j));
            Wr(:, j+1) = imag(W(:, j));
        end
        j = j + 2;
    else
        Vr(:, j) = real(V(:, j));
        if ~isempty(W)
            Wr(:, j) = real(W(:, j));
        end
        j = j + 1;
    end
end

end
