function quick_sort(A,lo,hi)
    # A-tablica, lo-punkt startowy, hi-punkt końcowy
    if lo < hi
        i = podziel_tablice(A,lo,hi)
        quick_sort(A,lo,i-1)
        quick_sort(A,i+1,hi)
    end
    return A
end

function podziel_tablice(A,lo,hi)
    # A-tablica, lo-punkt startowy, hi-punkt końcowy
    wartość = A[hi]
    pozycja = lo

    # Przechodzimy przez wszystkie wartości tablicy i jeśli są mniejsze od elementu podziału dajemy je na lewo
    for i in lo:hi-1
        if A[i] < wartość
            zamień(A, i, pozycja)
            pozycja +=1
        end
    end
    zamień(A,pozycja,hi)
    return pozycja
end

function zamień(A, i1, i2)
    # A-tablica, i1-pierwszy indeks, i2-drugi indeks
    if i1 != i2
        A[i1], A[i2] = A[i2], A[i1]
    end
end

C = rand(1:1000,1000)
issorted(C)
quick_sort(C,1,length(C))

print(C)

##

function heapify!(arr, n, i)
    # arr-tablica, n-rozmiar kopcaa, i-indeks drzewa
    largest = i # korzeń
    l = 2 * i # dziecko 1
    r = 2 * i + 1 # dziecko 2

    # zamieniamy korzeń z dzieckiem 1 jeśli istnieje
    if l < n && arr[largest] < arr[l]
        largest = l
    end

    # zamieniamy korzeń z dzieckiem 2 jeśli istnieje
    if r < n && arr[largest] < arr[r]
        largest = r
    end
 
    # Jeśli trzeba zamieniamy wartości tablicy
    if largest != i
        arr[i], arr[largest] = arr[largest], arr[i]
        heapify(arr, n, largest)
    end
end
 
 
function heapSort!(arr)
    n = length(arr)
 
    # Tworzenie maxymalnego kopca
    for i in range(div(n,2), 1, step=-1)
        heapify(arr, n, i)
    end

    # Wyciąganie kolejnych elementów
    for i in range(n, 1, step=-1)
        arr[i], arr[1] = arr[1], arr[i]
        heapify(arr, i, 1)
    end
end
 

A = rand(1:1000,1000)
heapSort(A)

print(A)
issorted(A)