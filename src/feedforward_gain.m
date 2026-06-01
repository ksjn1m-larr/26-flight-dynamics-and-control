function N = feedforward_gain(A, B, C, K)
%FEEDFORWARD_GAIN  Compute feed-forward gain for reference tracking.
%
%  N = feedforward_gain(A, B, C, K)
%
%  Control law:  u = -K x + N r
%  Steady-state condition  y_ss = r  gives:
%
%    N = -[ C (A - B K)^{-1} B ]^{-1}
%
%  Requires C (A-BK)^{-1} B to be square (p == m) and invertible.

Acl = A - B*K;
M   = C * (Acl \ B);   % DC gain of closed-loop from u_ff to y;  size p x m

if abs(det(M)) < 1e-10 * norm(M)^size(M,1)
    warning('feedforward_gain: DC gain matrix is near-singular. Feed-forward may be ill-conditioned.');
end

N = -inv(M);

end
