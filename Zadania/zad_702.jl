function missing_element(A)
    for i in 2:length(A)
        if A[i] - A[i-1] == 2
            return A[i-1]+1
        end
    end
    print("Brak luki o wielkości 1")
end

missing_element([1,2,3,4,5,6,7,8,10])