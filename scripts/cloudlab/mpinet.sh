#!/usr/bin/env bash
# mpinet.sh - imprime as opcoes --mca que fazem o OpenMPI usar a LAN EXPERIMENTAL
# do CloudLab (10.x, a rede dedicada entre os nos) em vez da rede de controle.
# Sobrescreva com MPI_NET=192.168.1.0/24 se a sua LAN usar outra faixa.
# Se nao houver LAN experimental, nao imprime nada (OpenMPI escolhe sozinho).
net=${MPI_NET:-}
if [ -z "$net" ]; then
  # interfaces reais (nao lo), endereco 10.x com prefixo de rede (nao /32)
  ip=$(ip -o -4 addr show | awk '$2!="lo"{print $4}' | grep -E '^10\.' \
       | grep -vE '/32$' | grep -v '^10\.0\.2\.' | head -1)
  [ -n "$ip" ] && net=$(python3 -c "import ipaddress,sys;print(ipaddress.ip_interface(sys.argv[1]).network)" "$ip")
fi
[ -n "$net" ] && echo "--mca btl_tcp_if_include $net --mca oob_tcp_if_include $net"
exit 0
