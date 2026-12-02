# -*- coding: utf-8 -*-
"""
Simulador probabilístico de inundação - Rolante/RS
Projeto Integrador - IFRS Campus Rolante

Usa apenas a biblioteca padrão do Python (sem pip install).

Como usar (no cmd, dentro da pasta do programa):
    python simulador_inundacao_rolante.py
ou, indicando os arquivos da ANA (pode ser .csv ou o .zip baixado):
    python simulador_inundacao_rolante.py 2950028_Chuvas.csv

O programa tem duas partes que se complementam:

  1) ANÁLISE ESTATÍSTICA (dados da ANA): soma a chuva em janelas de N dias,
     pega o máximo de cada ano e estima a probabilidade anual e o tempo de
     retorno de uma chuva (quão rara ela é).

  2) SIMULAÇÃO (Monte Carlo): simula hora a hora a chuva virando escoamento e
     elevando o nível do rio, repetindo milhares de vezes com valores sorteados
     para as incertezas. O resultado é a probabilidade de o rio atingir as
     cotas de atenção, de transbordamento e de inundação severa.
     A chuva dos últimos dias vem direto da série da ANA.

AVISO: protótipo educativo. Vários parâmetros do modelo de simulação são
suposições ainda sem calibração (veja "[CALIBRAR]" no código) e as cotas do rio
não têm fonte oficial. Não substitui os alertas da Defesa Civil.
"""

import calendar
import csv
import glob
import math
import os
import random
import sys
import zipfile
from bisect import bisect_left
from datetime import date, datetime, timedelta

# Um ano só entra no cálculo se tiver pelo menos esse número de dias medidos
# (evita contar anos com muitas falhas, em que o maior evento pode ter ficado
# de fora).
MIN_DIAS_ANO = 330

NOMES_MESES = ["Jan", "Fev", "Mar", "Abr", "Mai", "Jun",
               "Jul", "Ago", "Set", "Out", "Nov", "Dez"]


# ---------------------------------------------------------------------
# Funções auxiliares de formatação e entrada
# ---------------------------------------------------------------------
def fmt(valor, casas=1):
    return f"{valor:.{casas}f}".replace(".", ",")


def fmt_data(d):
    return d.strftime("%d/%m/%Y")


def pedir_numero(mensagem, padrao=None, minimo=None):
    while True:
        texto = input(mensagem).strip().replace(",", ".")
        if texto == "" and padrao is not None:
            return padrao
        try:
            valor = float(texto)
            if minimo is not None and valor < minimo:
                raise ValueError
            return valor
        except ValueError:
            print("Valor inválido. Tente de novo.")


def pedir_data(mensagem):
    while True:
        texto = input(mensagem).strip()
        if texto == "":
            return None
        try:
            return datetime.strptime(texto, "%d/%m/%Y").date()
        except ValueError:
            print("Data inválida. Use o formato dd/mm/aaaa.")


# ---------------------------------------------------------------------
# Leitura dos dados da ANA
# ---------------------------------------------------------------------
def ler_linhas(caminho):
    if caminho.lower().endswith(".zip"):
        with zipfile.ZipFile(caminho) as pacote:
            nomes = [n for n in pacote.namelist() if n.lower().endswith(".csv")]
            if not nomes:
                raise ValueError("não há arquivo .csv dentro do .zip")
            dados = pacote.read(nomes[0])
    else:
        with open(caminho, "rb") as arquivo:
            dados = arquivo.read()
    # Os arquivos da ANA usam a codificação latin-1.
    return dados.decode("latin-1").splitlines()


def para_numero(texto):
    texto = (texto or "").strip().strip('"')
    if texto == "":
        return None
    return float(texto.replace(",", "."))


def carregar_estacao(caminho):
    linhas = ler_linhas(caminho)

    inicio = None
    for i, linha in enumerate(linhas):
        if linha.startswith("EstacaoCodigo"):
            inicio = i
            break
    if inicio is None:
        raise ValueError("cabeçalho 'EstacaoCodigo' não encontrado")

    chuva = {}
    codigo = ""
    descartados = 0  # dias com chuva acumulada (status 4)
    for registro in csv.DictReader(linhas[inicio:], delimiter=";"):
        codigo = registro["EstacaoCodigo"]
        try:
            _, mes, ano = registro["Data"].split("/")
            ano, mes = int(ano), int(mes)
        except ValueError:
            continue
        for dia in range(1, 32):
            try:
                data = date(ano, mes, dia)
            except ValueError:
                break  # o mês não tem esse dia
            valor = para_numero(registro.get("Chuva%02d" % dia))
            status = (registro.get("Chuva%02dStatus" % dia) or "").strip()
            if status == "4":
                # Status 4 = chuva ACUMULADA: o valor soma vários dias (por
                # exemplo, o período em que o pluviômetro não foi lido) e foi
                # lançado em um único dia. Não é chuva de um dia só, então
                # fica de fora da série diária.
                descartados += 1
                continue
            if valor is None or status == "0":
                continue  # sem medição
            chuva[data] = valor

    if not chuva:
        raise ValueError("nenhuma chuva diária encontrada")
    return {"codigo": codigo, "arquivo": os.path.basename(caminho),
            "chuva": chuva, "acumulados_descartados": descartados}


# ---------------------------------------------------------------------
# Cálculos
# ---------------------------------------------------------------------
def lacunas(chuva):
    resultado = []
    inicio = None
    dia = min(chuva)
    ultimo = max(chuva)
    while dia <= ultimo:
        if dia not in chuva:
            if inicio is None:
                inicio = dia
        elif inicio is not None:
            resultado.append((inicio, dia - timedelta(days=1)))
            inicio = None
        dia += timedelta(days=1)
    return resultado


def dias_medidos_por_ano(chuva):
    contagem = {}
    for dia in chuva:
        contagem[dia.year] = contagem.get(dia.year, 0) + 1
    return contagem


def medias_mensais(chuva):
    dias_mes = {}
    totais = {}
    for dia, valor in chuva.items():
        chave = (dia.year, dia.month)
        dias_mes[chave] = dias_mes.get(chave, 0) + 1
        totais[chave] = totais.get(chave, 0.0) + valor
    somas = {m: 0.0 for m in range(1, 13)}
    quantidade = {m: 0 for m in range(1, 13)}
    for (ano, mes), total in totais.items():
        if dias_mes[(ano, mes)] == calendar.monthrange(ano, mes)[1]:
            somas[mes] += total
            quantidade[mes] += 1
    return {m: (somas[m] / quantidade[m] if quantidade[m] else None,
                quantidade[m]) for m in range(1, 13)}


def totais_anuais(chuva):
    anos = {}
    for dia, valor in chuva.items():
        anos[dia.year] = anos.get(dia.year, 0.0) + valor
    return anos


def acumulados(chuva, n):
    resultado = {}
    for fim in chuva:
        total = 0.0
        for k in range(n):
            valor = chuva.get(fim - timedelta(days=k))
            if valor is None:
                break
            total += valor
        else:
            resultado[fim] = total
    return resultado


def maximos_anuais(chuva, n):
    dias_ano = dias_medidos_por_ano(chuva)
    maximos = {}
    for fim, valor in acumulados(chuva, n).items():
        if dias_ano[fim.year] < MIN_DIAS_ANO:
            continue
        if fim.year not in maximos or valor > maximos[fim.year][0]:
            maximos[fim.year] = (valor, fim)
    return maximos


def prob_anual(maximos, valor):
    n = len(maximos)
    m = sum(1 for v, _ in maximos.values() if v >= valor)
    return (m + 1) / (n + 1)


def classificar(tempo_retorno):
    if tempo_retorno < 2:
        return "BAIXO"
    if tempo_retorno < 10:
        return "MODERADO"
    if tempo_retorno < 50:
        return "ALTO"
    return "MUITO ALTO"


def maiores_eventos(chuva, n, quantos=10):
    ordenados = sorted(acumulados(chuva, n).items(),
                       key=lambda par: par[1], reverse=True)
    escolhidos = []
    for fim, valor in ordenados:
        if all(abs((fim - f).days) > 7 for f, _ in escolhidos):
            escolhidos.append((fim, valor))
        if len(escolhidos) == quantos:
            break
    return escolhidos


# ---------------------------------------------------------------------
# Telas do menu
# ---------------------------------------------------------------------
def mostrar_resumo(est):
    chuva = est["chuva"]
    primeiro, ultimo = min(chuva), max(chuva)
    total_dias = (ultimo - primeiro).days + 1
    buracos = lacunas(chuva)
    anos_validos = [a for a, d in dias_medidos_por_ano(chuva).items()
                    if d >= MIN_DIAS_ANO]
    print(f"\nPosto {est['codigo']} (arquivo {est['arquivo']})")
    print(f"Período: {fmt_data(primeiro)} a {fmt_data(ultimo)}")
    print(f"Dias com medição: {len(chuva)} de {total_dias} "
          f"({fmt(100 * len(chuva) / total_dias)}%)")
    print(f"Anos com pelo menos {MIN_DIAS_ANO} dias medidos "
          f"(usados nas probabilidades): {len(anos_validos)}")
    longas = [(i, f) for i, f in buracos if (f - i).days + 1 >= 30]
    print(f"Dias com chuva acumulada de vários dias (status 4), descartados: "
          f"{est['acumulados_descartados']}")
    print(f"Lacunas: {len(buracos)} no total, {len(longas)} com 30 dias ou mais:")
    for inicio, fim in longas:
        print(f"  {fmt_data(inicio)} a {fmt_data(fim)} "
              f"({(fim - inicio).days + 1} dias)")


def mostrar_medias_mensais(est):
    print("\nMédia mensal de chuva (só meses completos):")
    for mes, (media, qtd) in medias_mensais(est["chuva"]).items():
        if media is not None:
            print(f"  {NOMES_MESES[mes - 1]}: {fmt(media):>7} mm  ({qtd} meses)")


def mostrar_totais_anuais(est):
    dias_ano = dias_medidos_por_ano(est["chuva"])
    print("\nTotal anual de chuva:")
    for ano, total in sorted(totais_anuais(est["chuva"]).items()):
        aviso = "" if dias_ano[ano] >= MIN_DIAS_ANO else \
            f"  (incompleto: {dias_ano[ano]} dias medidos)"
        print(f"  {ano}: {fmt(total):>8} mm{aviso}")


def mostrar_maiores_eventos(est, estado):
    n = estado["janela"]
    print(f"\nMaiores acumulados de {n} dia(s) seguidos:")
    for fim, valor in maiores_eventos(est["chuva"], n):
        inicio = fim - timedelta(days=n - 1)
        print(f"  {fmt_data(inicio)} a {fmt_data(fim)}: {fmt(valor):>7} mm")


def consultar_risco(est, estado):
    n = estado["janela"]
    chuva = est["chuva"]
    maximos = maximos_anuais(chuva, n)
    todos = sorted(acumulados(chuva, n).values())

    atual = pedir_numero(f"\nChuva acumulada nos últimos {n} dia(s), em mm: ",
                         minimo=0)
    percentil = 100.0 * bisect_left(todos, atual) / len(todos)
    p = prob_anual(maximos, atual)
    retorno = 1 / p

    print(f"\n--- Resultado (posto {est['codigo']}, janela de {n} dia(s)) ---")
    print(f"Em {fmt(percentil)}% dos períodos de {n} dia(s) do histórico "
          f"choveu menos do que isso.")
    print(f"Probabilidade de uma chuva assim ou maior em um ano qualquer: "
          f"{fmt(100 * p)}%")
    print(f"Tempo de retorno estimado: cerca de {fmt(retorno)} ano(s)")
    print(f"Raridade da chuva: {classificar(retorno)}")
    print(f"(base: {len(maximos)} anos com dados suficientes)")

    if estado["limiar"] is not None:
        limiar = estado["limiar"]
        p_lim = prob_anual(maximos, limiar)
        anos_acima = sum(1 for v, _ in maximos.values() if v >= limiar)
        print(f"\nLimiar de inundação ({fmt(limiar)} mm em {n} dia(s)): "
              f"atingido em {anos_acima} dos {len(maximos)} anos "
              f"(probabilidade anual de cerca de {fmt(100 * p_lim)}%).")
        if atual >= limiar:
            print("ATENÇÃO: a chuva informada ATINGE ou SUPERA o limiar.")
        else:
            print("A chuva informada está abaixo do limiar.")
    else:
        print("\nDica: use a opção 6 para definir um limiar a partir de "
              "inundações conhecidas.")

    print("\nAviso: exercício acadêmico. Siga sempre os alertas oficiais da "
          "Defesa Civil.")


def calibrar_limiar(est, estado):
    n = estado["janela"]
    acum = acumulados(est["chuva"], n)
    print(f"\nInforme datas de inundações conhecidas (dd/mm/aaaa), de preferência "
          f"o último dia de chuva forte.\nO programa calcula o acumulado de "
          f"{n} dia(s) até cada data. Linha vazia para terminar.")
    valores = []
    while True:
        dia = pedir_data("Data: ")
        if dia is None:
            break
        if dia in acum:
            print(f"  Acumulado de {n} dia(s) até {fmt_data(dia)}: "
                  f"{fmt(acum[dia])} mm")
            valores.append(acum[dia])
        else:
            print("  Sem dados completos nesse período.")
    if valores:
        sugestao = min(valores)
        print(f"\nMenor acumulado entre as inundações informadas: "
              f"{fmt(sugestao)} mm")
        resposta = input("Usar esse valor como limiar? (s/n): ").strip().lower()
        if resposta.startswith("s"):
            estado["limiar"] = sugestao
            print(f"Limiar definido: {fmt(sugestao)} mm em {n} dia(s).")


def mudar_janela(estado):
    n = pedir_numero(f"Nova janela em dias [atual {estado['janela']}]: ",
                     padrao=estado["janela"], minimo=1)
    n = int(n)
    if n != estado["janela"]:
        estado["janela"] = n
        estado["limiar"] = None  # o limiar antigo era de outra janela
        print("Janela alterada. O limiar foi apagado (use a opção 6 de novo).")


def escolher_estacao(estacoes):
    print("\nEstações carregadas:")
    for i, est in enumerate(estacoes, start=1):
        print(f"  {i} - posto {est['codigo']} ({est['arquivo']})")
    escolha = int(pedir_numero("Escolha o número: ", minimo=1))
    return estacoes[min(escolha, len(estacoes)) - 1]




# ---------------------------------------------------------------------
# Simulação (Monte Carlo)
# ---------------------------------------------------------------------
PARAMETROS = {
    # --- Bacia --- [CALIBRAR] todos os valores abaixo são suposições
    "area_bacia_km2": 300.0,         # TODO: conferir (outro trabalho cita 815 km2)
    "armazenamento_solo_mm": 100.0,
    "cn_solo_seco": 55,              # número da curva (SCS-CN), solo seco
    "cn_solo_umido": 90,             # número da curva (SCS-CN), solo saturado
    "incerteza_cn": 4.0,
    "k_reservatorio_h": (3.0, 8.0),  # atraso da bacia, em horas
    "horas_pos_chuva": 36,
    # curva-chave simplificada do rio: nivel = h0 + a * vazao**b
    "h0": 0.5,
    "a": 0.12,
    "b": 0.55,
    "incerteza_a": 0.10,
    # umidade do solo
    "peso_sensor_umidade": 0.6,
    "chuva_5d_saturacao_mm": 80.0,
    "incerteza_umidade": 0.05,
    # chuva
    "incerteza_previsao": 0.25,
}

# Cotas de referência do rio, em metros. [CALIBRAR] buscar fonte oficial
# (Defesa Civil de Rolante / Alerta Rolante).
COTAS = {"atencao": 3.5, "transbordamento": 4.5, "severa": 5.5}

NIVEL_INICIAL_PADRAO = 1.0  # m, sem medição do rio (suposição)

# Inundações com mês conhecido, da Tabela 1 de Gossler (2023), que reúne
# registros da Prefeitura de Rolante e do CPRM (2012). (ano, mês)
EVENTOS_REGISTRADOS = [(1982, 7), (2001, 7), (2009, 9), (2010, 11), (2011, 2),
                       (2011, 4), (2011, 7), (2013, 8), (2015, 7), (2018, 9),
                       (2020, 6), (2022, 5), (2023, 3)]


def limitar(x, minimo, maximo):
    return max(minimo, min(maximo, x))


def umidade_efetiva(umidade_sensor, chuva_5d_mm, ruido):
    p = PARAMETROS
    umid_chuva = limitar(chuva_5d_mm / p["chuva_5d_saturacao_mm"], 0.0, 1.0)
    if umidade_sensor is None:
        umid = umid_chuva
    else:
        umid = (p["peso_sensor_umidade"] * umidade_sensor
                + (1 - p["peso_sensor_umidade"]) * umid_chuva)
    return limitar(umid + ruido, 0.0, 1.0)


def hietograma(chuva_total_mm, duracao_h):
    pico = random.uniform(0, duracao_h)
    sigma = max(0.5, duracao_h * random.uniform(0.15, 0.40))
    pesos = [math.exp(-0.5 * (((h + 0.5) - pico) / sigma) ** 2)
             for h in range(duracao_h)]
    soma = sum(pesos)
    return [chuva_total_mm * w / soma for w in pesos]


def escoamento_scs(chuva_acumulada_mm, cn):
    s = 25400.0 / cn - 254.0   # retenção potencial
    ia = 0.2 * s               # perdas iniciais
    if chuva_acumulada_mm <= ia:
        return 0.0
    return (chuva_acumulada_mm - ia) ** 2 / (chuva_acumulada_mm - ia + s)


def vazao_de_nivel(nivel_m, a):
    p = PARAMETROS
    if nivel_m <= p["h0"]:
        return 0.0
    return ((nivel_m - p["h0"]) / a) ** (1.0 / p["b"])


def nivel_de_vazao(vazao_m3s, a):
    p = PARAMETROS
    return p["h0"] + a * vazao_m3s ** p["b"]


def uma_rodada(cenario):
    p = PARAMETROS
    duracao = cenario["duracao_h"]

    s = p["incerteza_previsao"]
    chuva_total = cenario["chuva_mm"] * random.lognormvariate(-0.5 * s * s, s)
    umid = umidade_efetiva(cenario["umidade_solo"], cenario["chuva_5d_mm"],
                           random.gauss(0.0, p["incerteza_umidade"]))
    cn_base = p["cn_solo_seco"] + (p["cn_solo_umido"] - p["cn_solo_seco"]) * umid
    cn = limitar(random.gauss(cn_base, p["incerteza_cn"]), 30, 98)
    k = random.uniform(*p["k_reservatorio_h"])
    a = max(p["a"] * random.gauss(1.0, p["incerteza_a"]), 0.01)

    vazao_base = vazao_de_nivel(cenario["nivel_inicial_m"], a)
    vazao = vazao_base
    alfa = 1.0 - math.exp(-1.0 / k)
    chuva_h = hietograma(chuva_total, duracao) + [0.0] * p["horas_pos_chuva"]

    acumulada = 0.0
    escoamento_anterior = 0.0
    nivel_max = cenario["nivel_inicial_m"]
    hora_pico = 0
    for hora, chuva in enumerate(chuva_h, start=1):
        acumulada += chuva
        escoamento_total = escoamento_scs(acumulada, cn)
        escoamento_hora = escoamento_total - escoamento_anterior
        escoamento_anterior = escoamento_total
        entrada_m3s = escoamento_hora * p["area_bacia_km2"] / 3.6
        vazao += alfa * ((vazao_base + entrada_m3s) - vazao)
        nivel = nivel_de_vazao(vazao, a)
        if nivel > nivel_max:
            nivel_max = nivel
            hora_pico = hora
    return nivel_max, hora_pico


def percentil(ordenada, fracao):
    return ordenada[int(fracao * (len(ordenada) - 1))]


def monte_carlo(cenario, n_rodadas=5000, semente=None):
    if semente is not None:
        random.seed(semente)
    resultados = [uma_rodada(cenario) for _ in range(n_rodadas)]
    picos = sorted(r[0] for r in resultados)
    return {
        "n": n_rodadas,
        "picos": picos,
        "prob_atencao": sum(x >= COTAS["atencao"] for x in picos) / n_rodadas,
        "prob_transbordo": sum(x >= COTAS["transbordamento"] for x in picos) / n_rodadas,
        "prob_severa": sum(x >= COTAS["severa"] for x in picos) / n_rodadas,
        "p5": percentil(picos, 0.05),
        "p50": percentil(picos, 0.50),
        "p95": percentil(picos, 0.95),
        "hora_pico_media": sum(r[1] for r in resultados) / n_rodadas,
    }


def cenario_da_ana(chuva, fim, janela):
    inicio = fim - timedelta(days=janela - 1)
    evento = 0.0
    for k in range(janela):
        v = chuva.get(inicio + timedelta(days=k))
        if v is None:
            return None
        evento += v
    antes = 0.0
    for k in range(1, 6):
        v = chuva.get(inicio - timedelta(days=k))
        if v is None:
            return None
        antes += v
    return {"chuva_mm": evento, "duracao_h": janela * 24, "chuva_5d_mm": antes,
            "umidade_solo": None,
            "nivel_inicial_m": NIVEL_INICIAL_PADRAO}


def histograma_ascii(picos, n_faixas=12, largura=40):
    minimo, maximo = picos[0], picos[-1]
    if maximo - minimo < 1e-9:
        print(f"  Todos os resultados ficaram em {fmt(minimo, 2)} m")
        return
    passo = (maximo - minimo) / n_faixas
    contagem = [0] * n_faixas
    for x in picos:
        contagem[min(int((x - minimo) / passo), n_faixas - 1)] += 1
    maior = max(contagem)
    for i, c in enumerate(contagem):
        ini, fim = minimo + i * passo, minimo + (i + 1) * passo
        barra = "#" * int(c / maior * largura)
        marca = " <- transbordo" if ini <= COTAS["transbordamento"] < fim else ""
        print(f"  {fmt(ini, 2):>5}-{fmt(fim, 2):>5} m | {barra} "
              f"{fmt(100 * c / len(picos))}%{marca}")


def mostrar_simulacao(res, cenario):
    print(f"\n=== RESULTADO DA SIMULAÇÃO ({res['n']} rodadas) ===")
    print(f"Cenário: chuva {fmt(cenario['chuva_mm'])} mm em "
          f"{cenario['duracao_h']} h | chuva dos 5 dias anteriores "
          f"{fmt(cenario['chuva_5d_mm'])} mm | nível inicial do rio "
          f"{fmt(cenario['nivel_inicial_m'])} m")
    print(f"Nível máximo mais provável (mediana): {fmt(res['p50'], 2)} m")
    print(f"Faixa de 90% dos casos (P5 a P95):    "
          f"{fmt(res['p5'], 2)} m a {fmt(res['p95'], 2)} m")
    print(f"Hora média do pico após o início:     {fmt(res['hora_pico_media'])} h")
    print("\nProbabilidades de o rio atingir:")
    print(f"  Atenção (>= {fmt(COTAS['atencao'])} m):          "
          f"{fmt(100 * res['prob_atencao'])}%")
    print(f"  Transbordamento (>= {fmt(COTAS['transbordamento'])} m):  "
          f"{fmt(100 * res['prob_transbordo'])}%")
    print(f"  Inundação severa (>= {fmt(COTAS['severa'])} m):   "
          f"{fmt(100 * res['prob_severa'])}%")
    print("\nDistribuição do nível máximo:")
    histograma_ascii(res["picos"])
    print("\nAviso: protótipo educativo, parâmetros e cotas NÃO calibrados. "
          "Siga a Defesa Civil.")


# ---------------------------------------------------------------------
# Telas da simulação
# ---------------------------------------------------------------------
def simular_data_historica(est, estado):
    n = estado["janela"]
    print(f"\nO evento será a chuva dos {n} dia(s) que terminam na data informada.")
    dia = pedir_data("Data final do evento (dd/mm/aaaa): ")
    if dia is None:
        return
    cen = cenario_da_ana(est["chuva"], dia, n)
    if cen is None:
        print("Sem dados completos da ANA nesse período (ou nos 5 dias antes).")
        return
    nivel = pedir_numero(f"Nível atual do rio em metros [padrão "
                         f"{fmt(NIVEL_INICIAL_PADRAO)}]: ",
                         padrao=NIVEL_INICIAL_PADRAO, minimo=0)
    cen["nivel_inicial_m"] = nivel
    mostrar_simulacao(monte_carlo(cen), cen)


def simular_manual(estado):
    print("\nInforme o cenário (use vírgula ou ponto nos decimais):")
    cen = {
        "chuva_mm": pedir_numero("Chuva total prevista (mm): ", minimo=0),
        "duracao_h": int(pedir_numero("Duração da chuva (horas): ", minimo=1)),
        "chuva_5d_mm": pedir_numero("Chuva dos últimos 5 dias (mm): ", minimo=0),
        "umidade_solo": None,
        "nivel_inicial_m": pedir_numero(
            f"Nível atual do rio (m) [padrão {fmt(NIVEL_INICIAL_PADRAO)}]: ",
            padrao=NIVEL_INICIAL_PADRAO, minimo=0),
    }
    mostrar_simulacao(monte_carlo(cen), cen)


def validar_eventos(est, estado):
    n = estado["janela"]
    chuva = est["chuva"]
    print(f"\n=== VALIDAÇÃO (janela de {n} dia(s), 1000 rodadas por evento) ===")
    print("Parte 1 - inundações conhecidas (a simulação deveria dar prob. alta):")
    for nome, dia in (("Janeiro/2017", date(2017, 1, 5)),
                      ("Maio/2024", date(2024, 5, 2))):
        cen = cenario_da_ana(chuva, dia, n)
        if cen is None:
            print(f"  {nome}: sem dados completos.")
            continue
        r = monte_carlo(cen, 1000, semente=42)
        print(f"  {nome}: chuva {fmt(cen['chuva_mm'])} mm em {n} dia(s) | "
              f"nível mediano {fmt(r['p50'], 2)} m | "
              f"prob. de transbordamento {fmt(100 * r['prob_transbordo'])}%")

    print("\nParte 2 - o maior evento de cada ano (teste de alarmes falsos):")
    maximos = maximos_anuais(chuva, n)
    alarmes = 0
    probs = []
    for ano in sorted(maximos):
        valor, fim = maximos[ano]
        cen = cenario_da_ana(chuva, fim, n)
        if cen is None:
            continue
        r = monte_carlo(cen, 300, semente=ano)
        probs.append((r["prob_transbordo"], ano, fim, cen["chuva_mm"]))
        if r["prob_transbordo"] >= 0.5:
            alarmes += 1
    print(f"  Anos testados: {len(probs)}")
    print(f"  Anos em que a simulação indicou transbordamento provável "
          f"(>= 50%): {alarmes}")
    print("  Maiores probabilidades:")
    for p, ano, fim, mm in sorted(probs, reverse=True)[:6]:
        print(f"    {fmt_data(fim)}: {fmt(mm)} mm -> {fmt(100 * p)}%")
    print("\nParte 3 - inundações registradas na Prefeitura/CPRM (mês do evento):")
    print("  Usa o maior acumulado de {} dia(s) terminando no mês indicado.".format(n))
    acum = acumulados(chuva, n)
    for ano, mes in EVENTOS_REGISTRADOS:
        cand = [(v, d) for d, v in acum.items() if d.year == ano and d.month == mes]
        if not cand:
            print(f"  {mes:02d}/{ano}: sem dados completos na série.")
            continue
        v, d = max(cand)
        cen = cenario_da_ana(chuva, d, n)
        if cen is None or v < 1:
            print(f"  {mes:02d}/{ano}: dados insuficientes.")
            continue
        r = monte_carlo(cen, 500, semente=ano * 100 + mes)
        print(f"  {mes:02d}/{ano}: {fmt(v)} mm (até {fmt_data(d)}) | "
              f"nível mediano {fmt(r['p50'], 2)} m | "
              f"prob. de transbordamento {fmt(100 * r['prob_transbordo'])}%")
    print("  Se o modelo não indica transbordamento nesses meses, as cotas ou os "
          "parâmetros precisam ser revistos (ou a chuva do posto não representa o evento).")

    print("\nCompare: se o modelo alerta em muitos anos sem inundação conhecida, "
          "os parâmetros precisam ser calibrados.")
    print("Aviso: protótipo educativo. Siga a Defesa Civil.")


# ---------------------------------------------------------------------
# Programa principal
# ---------------------------------------------------------------------
def encontrar_arquivos(argumentos):
    if argumentos:
        return argumentos
    pasta = os.path.dirname(os.path.abspath(__file__))
    return sorted(glob.glob(os.path.join(pasta, "*Chuvas*.csv")) +
                  glob.glob(os.path.join(pasta, "*.zip")))


def main():
    estacoes = []
    codigos = set()
    for caminho in encontrar_arquivos(sys.argv[1:]):
        try:
            est = carregar_estacao(caminho)
        except Exception as erro:
            print(f"Não foi possível ler {caminho}: {erro}")
            continue
        if est["codigo"] not in codigos:
            codigos.add(est["codigo"])
            estacoes.append(est)

    if not estacoes:
        print("Nenhum arquivo da ANA encontrado.")
        print("Coloque o .csv (ou o .zip) na mesma pasta do programa, ou rode:")
        print("    python simulador_inundacao_rolante.py caminho\\do\\arquivo.csv")
        return

    est = estacoes[0]
    estado = {"janela": 3, "limiar": None}

    print("=" * 60)
    print(" Simulador probabilístico de inundação - Rolante/RS")
    print("=" * 60)

    while True:
        print(f"\n[posto {est['codigo']} | janela: {estado['janela']} dia(s) | "
              f"limiar: "
              f"{'não definido' if estado['limiar'] is None else fmt(estado['limiar']) + ' mm'}]")
        print(" --- Análise estatística (dados da ANA) ---")
        print(" 1 - Resumo da série")
        print(" 2 - Médias mensais de chuva")
        print(" 3 - Totais anuais")
        print(" 4 - Maiores eventos de chuva")
        print(" 5 - Consultar raridade da chuva (probabilidade e tempo de retorno)")
        print(" 6 - Calibrar limiar com inundações conhecidas")
        print(" 7 - Mudar a janela de dias acumulados")
        print(" --- Simulação (Monte Carlo) ---")
        print(" 8 - Simular a partir de uma data da série da ANA")
        print(" 9 - Simular informando a chuva manualmente")
        print("10 - Validar a simulação (2017, 2024 e maiores eventos de cada ano)")
        if len(estacoes) > 1:
            print("11 - Trocar de estação")
        print(" 0 - Sair")
        try:
            opcao = input("Opção: ").strip()
        except EOFError:
            break

        if opcao == "0":
            break
        elif opcao == "1":
            mostrar_resumo(est)
        elif opcao == "2":
            mostrar_medias_mensais(est)
        elif opcao == "3":
            mostrar_totais_anuais(est)
        elif opcao == "4":
            mostrar_maiores_eventos(est, estado)
        elif opcao == "5":
            consultar_risco(est, estado)
        elif opcao == "6":
            calibrar_limiar(est, estado)
        elif opcao == "7":
            mudar_janela(estado)
        elif opcao == "8":
            simular_data_historica(est, estado)
        elif opcao == "9":
            simular_manual(estado)
        elif opcao == "10":
            validar_eventos(est, estado)
        elif opcao == "11" and len(estacoes) > 1:
            est = escolher_estacao(estacoes)
        else:
            print("Opção inválida.")


if __name__ == "__main__":
    main()
