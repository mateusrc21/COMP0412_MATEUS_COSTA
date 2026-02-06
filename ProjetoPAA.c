#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MIN(a, b) ((a) < (b) ? (a) : (b))

// Custos definidos no problema
#define COST_MATCH 0
#define COST_MISMATCH 1
#define COST_GAP 2

// Buffers globais para reconstrução da resposta
// Como |X|, |Y| <= 10000, o alinhamento pode ter no max 20000 caracteres.
char *final_x;
char *final_y;
int res_idx = 0;

// Função para calcular apenas a última linha de custos (Espaço Linear)
// Retorna um array com os custos de alinhar 'str1' com prefixos de 'str2'
int* get_last_row(const char *str1, int len1, const char *str2, int len2) {
    // Alocamos apenas uma linha (e usamos uma temp) para economizar memória
    // Tamanho len2 + 1
    int *prev = (int*)malloc((len2 + 1) * sizeof(int));
    int *curr = (int*)malloc((len2 + 1) * sizeof(int));

    // Inicialização da primeira linha (tudo gap)
    for (int j = 0; j <= len2; j++) {
        prev[j] = j * COST_GAP;
    }

    // Avança linha por linha (caracteres de str1)
    for (int i = 1; i <= len1; i++) {
        curr[0] = i * COST_GAP;
        for (int j = 1; j <= len2; j++) {
            int cost_diag = prev[j-1] + (str1[i-1] == str2[j-1] ? COST_MATCH : COST_MISMATCH);
            int cost_up   = prev[j] + COST_GAP;     // X[i] com gap
            int cost_left = curr[j-1] + COST_GAP;   // Gap com Y[j]
            
            curr[j] = MIN(cost_diag, MIN(cost_up, cost_left));
        }
        // Copia curr para prev
        // Em C, podemos apenas trocar os ponteiros, mas memcpy é seguro
        memcpy(prev, curr, (len2 + 1) * sizeof(int));
    }

    free(curr);
    return prev; // Retorna a última linha calculada
}

// Caso base: Needleman-Wunsch padrão com Backtracking e Regras de Desempate
// Usado quando len1 <= 1 para garantir a prioridade exata
void solve_base_case(const char *x, int len_x, const char *y, int len_y) {
    // Aloca matriz completa apenas para o caso pequeno
    int rows = len_x + 1;
    int cols = len_y + 1;
    
    // Alocação linear para matriz 2D pequena
    int **dp = (int**)malloc(rows * sizeof(int*));
    for (int i = 0; i < rows; i++) dp[i] = (int*)malloc(cols * sizeof(int));

    // Preenchimento DP
    for (int i = 0; i <= len_x; i++) dp[i][0] = i * COST_GAP;
    for (int j = 0; j <= len_y; j++) dp[0][j] = j * COST_GAP;

    for (int i = 1; i <= len_x; i++) {
        for (int j = 1; j <= len_y; j++) {
            int cost = (x[i-1] == y[j-1]) ? COST_MATCH : COST_MISMATCH;
            int val_diag = dp[i-1][j-1] + cost;
            int val_up   = dp[i-1][j] + COST_GAP;
            int val_left = dp[i][j-1] + COST_GAP;
            
            dp[i][j] = MIN(val_diag, MIN(val_up, val_left));
        }
    }

    // Backtracking com Prioridade: Diagonal > Cima > Esquerda
    int i = len_x;
    int j = len_y;
    
    // Armazenar temporariamente o alinhamento local invertido
    char *buf_x = (char*)malloc((len_x + len_y + 1) * sizeof(char));
    char *buf_y = (char*)malloc((len_x + len_y + 1) * sizeof(char));
    int idx = 0;

    while (i > 0 || j > 0) {
        int current_score = dp[i][j];
        int score_diag = 1e9, score_up = 1e9, score_left = 1e9;
        
        int cost_trans = 0;
        if (i > 0 && j > 0) {
            cost_trans = (x[i-1] == y[j-1]) ? COST_MATCH : COST_MISMATCH;
            score_diag = dp[i-1][j-1] + cost_trans;
        }
        if (i > 0) score_up = dp[i-1][j] + COST_GAP;
        if (j > 0) score_left = dp[i][j-1] + COST_GAP;

        // Prioridade 1: Diagonal
        if (i > 0 && j > 0 && current_score == score_diag) {
            buf_x[idx] = x[i-1];
            buf_y[idx] = y[j-1];
            i--; j--;
        }
        // Prioridade 2: Cima (Gap em Y)
        else if (i > 0 && current_score == score_up) {
            buf_x[idx] = x[i-1];
            buf_y[idx] = '-';
            i--;
        }
        // Prioridade 3: Esquerda (Gap em X)
        else {
            buf_x[idx] = '-';
            buf_y[idx] = y[j-1];
            j--;
        }
        idx++;
    }

    // Escrever no buffer global (invertendo a ordem do backtracking)
    while (idx > 0) {
        idx--;
        final_x[res_idx] = buf_x[idx];
        final_y[res_idx] = buf_y[idx];
        res_idx++;
    }

    // Limpeza
    free(buf_x); free(buf_y);
    for (int k = 0; k < rows; k++) free(dp[k]);
    free(dp);
}

// Algoritmo de Hirschberg (Divisão e Conquista)
void hirschberg(const char *x, int len_x, const char *y, int len_y) {
    if (len_x <= 1) {
        solve_base_case(x, len_x, y, len_y);
        return;
    }

    int mid = len_x / 2;

    // Calcular custos da metade superior (esquerda no diagrama padrão)
    // X[0...mid] contra todo Y
    int *score_L = get_last_row(x, mid, y, len_y);

    // Calcular custos da metade inferior (direita no diagrama padrão)
    // Precisamos inverter as strings para calcular 'de trás para frente'
    // X[mid...end] contra todo Y
    // Criar strings invertidas
    int len_x_right = len_x - mid;
    char *x_rev = (char*)malloc((len_x_right + 1) * sizeof(char));
    char *y_rev = (char*)malloc((len_y + 1) * sizeof(char));
    
    for(int k=0; k<len_x_right; k++) x_rev[k] = x[len_x - 1 - k];
    x_rev[len_x_right] = '\0';
    
    for(int k=0; k<len_y; k++) y_rev[k] = y[len_y - 1 - k];
    y_rev[len_y] = '\0';

    int *score_R = get_last_row(x_rev, len_x_right, y_rev, len_y);

    // Encontrar o ponto de corte ótimo
    int split_idx = -1;
    int min_total = 2000000000; // Infinito

    // score_L[j] é o custo de alinhar X_top com Y[0...j]
    // score_R[len_y - j] é o custo de alinhar X_bottom com Y[j...end]
    // Iteramos j de 0 a len_y
    for (int j = 0; j <= len_y; j++) {
        int total = score_L[j] + score_R[len_y - j];
        if (total < min_total) {
            min_total = total;
            split_idx = j;
        }
        // Nota: Se total == min_total, mantemos o split_idx atual (menor índice)
        // conforme regra do problema.
    }

    // Limpeza temporária
    free(score_L);
    free(score_R);
    free(x_rev);
    free(y_rev);

    // Recursão
    hirschberg(x, mid, y, split_idx); // Parte superior esquerda
    hirschberg(x + mid, len_x - mid, y + split_idx, len_y - split_idx); // Parte inferior direita
}

int main() {
    // Alocar buffers grandes para entrada
    char *X = (char*)malloc(10005 * sizeof(char));
    char *Y = (char*)malloc(10005 * sizeof(char));

    if (scanf("%s", X) != 1) return 0;
    if (scanf("%s", Y) != 1) return 0;

    int n = strlen(X);
    int m = strlen(Y);

    // Alocar buffers de saída
    final_x = (char*)malloc((n + m + 5) * sizeof(char));
    final_y = (char*)malloc((n + m + 5) * sizeof(char));

    // Primeiro, calculamos o custo total (pode ser feito com get_last_row simples)
    int *final_scores = get_last_row(X, n, Y, m);
    printf("%d\n", final_scores[m]);
    free(final_scores);

    // Reconstrói o alinhamento
    hirschberg(X, n, Y, m);

    // Finaliza strings e imprime
    final_x[res_idx] = '\0';
    final_y[res_idx] = '\0';

    printf("%s\n", final_x);
    printf("%s\n", final_y);

    free(X); free(Y);
    free(final_x); free(final_y);

    return 0;
}