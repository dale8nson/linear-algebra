module Determinant(det) where

import Data.Function (fix)
import Data.List (elemIndex, findIndex)
import Data.Maybe (fromJust)

comp m i j = m !! (i - 1) !! (j - 1)

col m j = [comp m i j | i <- [1 .. (length m)]]

rowsToColumns m = [col m n | n <- [1 .. length (head m)]]

columnsToRows = rowsToColumns

dot v1 v2 = if length v1 == 1 then head v1 * head v2 else head v1 * head v2 + dot (tail v1) (tail v2)

matmul m1 m2 = [[dot v1 v2 | v2 <- rowsToColumns m2] | v1 <- m1]

assign m i j val =
  [ [ if i' == i && j' == j
        then val
        else m !! i' !! j'
      | j' <- [0 .. (length (m !! i) - 1)]
    ]
    | i' <- [0 .. (length m - 1)]
  ]

data Sign n = Pos n | Neg n

newtype Mat = Mat [[Float]]

id n = [[if j == i then 1 else 0 | j <- [0 .. (n - 1)]] | i <- [0 .. (n - 1)]]

rowMul r s = [i * s | i <- r]

rowSub r s = [i - s | i <- r]

replaceRow :: (Eq a) => [[a]] -> Int -> [a] -> [[a]]
replaceRow mat idx row = [if idx' == idx then row else mat !! idx' | idx' <- [0 .. (length mat - 1)]]

factor mat pivotRowIdx columnIdx targetRowIdx = (mat !! targetRowIdx !! columnIdx) / (mat !! pivotRowIdx !! columnIdx)

subFactoredRow mat minuendIdx subtrahendIdx factor = [minuend - factor * term | (minuend, term) <- zip (mat !! minuendIdx) (mat !! subtrahendIdx)]

elim mat pivotRowIdx idxOfMaxNum columnIdx =
  fix
        ( \f mat' rowIdx ->
            if rowIdx < (length mat' - 1)
              then f (replaceRow mat' rowIdx (subFactoredRow mat' rowIdx pivotRowIdx (factor mat' pivotRowIdx columnIdx rowIdx  ))) (rowIdx + 1)
              else replaceRow mat' rowIdx (subFactoredRow mat' rowIdx pivotRowIdx (factor mat' pivotRowIdx columnIdx rowIdx ))
        )
        mat
        (pivotRowIdx + 1)

diagMul m = fix (\f i' -> if i' == length m - 1 then m !! i' !! i' else (m !! i' !! i') * f (i' + 1)) 0

swap :: [[a]] -> Int -> Int -> [[a]]
swap m n n' = [m !! i | i <- [if i' == n then n' else if i' == n' then n else i' | i' <- [0 .. (length m - 1)]]]

maxIndex l = fromJust (elemIndex (maximum l) l)

matUpper mat =
  fix
    ( \f columns columnIdx sign ->
        let idxOfMaxNum = maxIndex (columns !! columnIdx); rows = columnsToRows columns; pivotRowIdx = columnIdx
         in if columnIdx < (length columns - 1)
              then
                if idxOfMaxNum /= columnIdx
                  then f (rowsToColumns (elim (swap rows pivotRowIdx idxOfMaxNum) pivotRowIdx idxOfMaxNum columnIdx)) (columnIdx + 1) (sign * (-1))
                  else f (rowsToColumns (elim (columnsToRows columns) columnIdx idxOfMaxNum columnIdx)) (columnIdx + 1) sign
              else (elim (columnsToRows columns) columnIdx idxOfMaxNum columnIdx, sign)
    )
    (rowsToColumns mat)
    0
    1

det m = let (m', sign) = matUpper m in diagMul m' * sign
