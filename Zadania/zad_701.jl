function local_maximum(A, lo, hi)
    mid = (hi+lo)÷2

    if lo == hi
        return A[hi]

    elseif (A[mid] > A[mid-1]) & (A[mid] > A[mid+1])
        return A[mid]

    elseif A[mid] < A[mid-1]
        return local_maximum(A, lo, mid-1)
    end

    return local_maximum(A, mid+1, hi)

end

A = [1,2,3,4,5,8,2,1]
local_maximum(A, 1, length(A))