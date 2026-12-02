
# --------------------------------------------------
# GLOBAL DNA SEQUENCE ALIGNMENT
# Needleman-Wunsch Algorithm
# --------------------------------------------------

def global_align(
    sequence1,
    sequence2,
    match_score=1,
    mismatch_score=-1,
    gap_score=-2
):
    """
    Perform global alignment using the Needleman-Wunsch algorithm.

    Returns:
        (aligned_sequence1, aligned_sequence2, alignment_score)
    """

    if not isinstance(sequence1, str):
        raise TypeError("Sequence 1 must be a string.")

    if not isinstance(sequence2, str):
        raise TypeError("Sequence 2 must be a string.")

    scores = [match_score, mismatch_score, gap_score]

    for score in scores:
        if (
            not isinstance(score, (int, float))
            or isinstance(score, bool)
        ):
            raise TypeError("Alignment scores must be numbers.")

    rows = len(sequence1) + 1
    cols = len(sequence2) + 1

    matrix = [
        [0 for _ in range(cols)]
        for _ in range(rows)
    ]

    # Initialize first column.
    for i in range(1, rows):
        matrix[i][0] = i * gap_score

    # Initialize first row.
    for j in range(1, cols):
        matrix[0][j] = j * gap_score

    # Fill scoring matrix.
    for i in range(1, rows):
        for j in range(1, cols):

            if sequence1[i - 1] == sequence2[j - 1]:
                diagonal_score = (
                    matrix[i - 1][j - 1] + match_score
                )
            else:
                diagonal_score = (
                    matrix[i - 1][j - 1] + mismatch_score
                )

            up_score = matrix[i - 1][j] + gap_score
            left_score = matrix[i][j - 1] + gap_score

            matrix[i][j] = max(
                diagonal_score,
                up_score,
                left_score
            )

    # Traceback.
    aligned1 = []
    aligned2 = []

    i = len(sequence1)
    j = len(sequence2)

    while i > 0 or j > 0:

        if i > 0 and j > 0:

            if sequence1[i - 1] == sequence2[j - 1]:
                diagonal_score = (
                    matrix[i - 1][j - 1] + match_score
                )
            else:
                diagonal_score = (
                    matrix[i - 1][j - 1] + mismatch_score
                )

            if matrix[i][j] == diagonal_score:
                aligned1.append(sequence1[i - 1])
                aligned2.append(sequence2[j - 1])
                i -= 1
                j -= 1
                continue

        if i > 0 and matrix[i][j] == (
            matrix[i - 1][j] + gap_score
        ):
            aligned1.append(sequence1[i - 1])
            aligned2.append("-")
            i -= 1
            continue

        aligned1.append("-")
        aligned2.append(sequence2[j - 1])
        j -= 1

    aligned1.reverse()
    aligned2.reverse()

    alignment_score = matrix[-1][-1]

    return (
        "".join(aligned1),
        "".join(aligned2),
        alignment_score
    )


# --------------------------------------------------
# LOCAL DNA SEQUENCE ALIGNMENT
# Smith-Waterman Algorithm
# --------------------------------------------------

def local_align(
    sequence1,
    sequence2,
    match_score=2,
    mismatch_score=-1,
    gap_score=-2
):
    """
    Perform local alignment using the Smith-Waterman algorithm.

    Returns:
        (aligned_sequence1, aligned_sequence2, alignment_score)
    """

    if not isinstance(sequence1, str):
        raise TypeError("Sequence 1 must be a string.")

    if not isinstance(sequence2, str):
        raise TypeError("Sequence 2 must be a string.")

    scores = [match_score, mismatch_score, gap_score]

    for score in scores:
        if (
            not isinstance(score, (int, float))
            or isinstance(score, bool)
        ):
            raise TypeError("Alignment scores must be numbers.")

    rows = len(sequence1) + 1
    cols = len(sequence2) + 1

    # Initialize scoring matrix with zeros.
    matrix = [
        [0 for _ in range(cols)]
        for _ in range(rows)
    ]

    max_score = 0
    max_position = (0, 0)

    # Fill scoring matrix.
    for i in range(1, rows):
        for j in range(1, cols):

            if sequence1[i - 1] == sequence2[j - 1]:
                diagonal_score = (
                    matrix[i - 1][j - 1] + match_score
                )
            else:
                diagonal_score = (
                    matrix[i - 1][j - 1] + mismatch_score
                )

            up_score = matrix[i - 1][j] + gap_score
            left_score = matrix[i][j - 1] + gap_score

            matrix[i][j] = max(
                0,
                diagonal_score,
                up_score,
                left_score
            )

            if matrix[i][j] > max_score:
                max_score = matrix[i][j]
                max_position = (i, j)

    # Traceback from highest scoring cell.
    aligned1 = []
    aligned2 = []

    i, j = max_position

    while i > 0 and j > 0 and matrix[i][j] > 0:

        if sequence1[i - 1] == sequence2[j - 1]:
            diagonal_score = (
                matrix[i - 1][j - 1] + match_score
            )
        else:
            diagonal_score = (
                matrix[i - 1][j - 1] + mismatch_score
            )

        if matrix[i][j] == diagonal_score:
            aligned1.append(sequence1[i - 1])
            aligned2.append(sequence2[j - 1])
            i -= 1
            j -= 1

        elif matrix[i][j] == (
            matrix[i - 1][j] + gap_score
        ):
            aligned1.append(sequence1[i - 1])
            aligned2.append("-")
            i -= 1

        else:
            aligned1.append("-")
            aligned2.append(sequence2[j - 1])
            j -= 1

    aligned1.reverse()
    aligned2.reverse()

    return (
        "".join(aligned1),
        "".join(aligned2),
        max_score
    )
