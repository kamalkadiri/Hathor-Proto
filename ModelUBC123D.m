function mat = ModelUBC123D(m, ncx, ncy, ncz)
    tmp = reshape(m, ncz, ncx, ncy);
    mat = permute(flip(tmp, 1), [2,3,1]);
end