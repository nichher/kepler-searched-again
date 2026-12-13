function kr_seed(n)
% Seed Octave's generators (used by the socRandStreamManagerClass stand-in).
  rand('twister', n); randn('state', n);
end
