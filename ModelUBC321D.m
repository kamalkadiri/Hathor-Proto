function mat = ModelUBC321D(m3d)
    tmp = flip(permute(m3d, [3,1,2]), 1);
    mat = reshape(tmp, [], 1);
end