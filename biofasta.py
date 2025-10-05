"""
Модуль для работы с биологическими последовательностями в формате FASTA.

Содержит два основных класса:
- Seq: для представления отдельной последовательности
- FastaReader: для чтения и обработки FASTA файлов

Пример использования:
    >>> reader = FastaReader("sequences.fasta")
    >>> for seq in reader:
    ...     print(f"Заголовок: {seq.header}")
    ...     print(f"Длина: {len(seq)}")
    ...     print(f"Тип: {seq.alphabet()}")
"""

class Seq:
    """
    Класс предназначен для представления биологической последовательности из FASTA файла.
    
    Он хранит заголовок и последовательность, предоставляет методы для определения
    типа последовательности (DNA, RNA, Protein) и работы с данными.
    
    Атрибуты:
        - header (str): Полный заголовок последовательности (без символа '>')
        - sequence (str): Биологическая последовательность в верхнем регистре
        
    Пример:
        >>> seq = Seq("seq1 ДНК последовательность", "ATCGATCG")
        >>> print(seq.header)
        seq1 ДНК последовательность
        >>> len(seq)
        8
        >>> seq.alphabet()
        'DNA'
    
    Определение алфавитов для различных типов последовательностей:
    """
    # Определение алфавитов для различных типов последовательностей
    DNA_BASES = set('ATCGatcg')
    """Множество символов ДНК алфавита"""
    
    RNA_BASES = set('AUCGaucg')
    """Множество символов РНК алфавита"""
    
    PROTEIN_LETTERS = set('ACDEFGHIKLMNPQRSTVWYacdefghiklmnpqrstvwy*')
    """Множество символов белкового алфавита (стандартные аминокислоты и стоп-кодон)"""

    def __init__(self, header, sequence):
        """
        Инициализирует объект последовательности.
        
        Args:
            header (str): Заголовок FASTA записи (вся строка после символа '>')
            sequence (str): Биологическая последовательность
            
        ПРЕОБРАЗОВАНИЯ:
            - Заголовок очищается от пробелов по краям
            - Последовательность очищается от пробелов и переводов строк, приводится к верхнему регистру
        """

        self.header = header.strip()
        # Убираем пробелы и переводы строк из последовательности, приводим к верхнему регистру
        self.sequence = ''.join(sequence.split()).upper()
    
    def __str__(self):
        """
        Возвращает строковое представление последовательности в формате FASTA.
        
        Returns:
            str: Последовательность в формате FASTA с разбивкой по 60 символов в строке
            
        Пример:
            >>> seq = Seq("test", "ATCG" * 20)
            >>> print(seq)  # Выведет последовательность в FASTA формате
        """
        
        # Форматируем последовательность с переносами каждые 60 символов
        lines = [f'>{self.header}']
        for i in range(0, len(self.sequence), 60):
            lines.append(self.sequence[i:i+60])
        return '\n'.join(lines)
    
    def __len__(self):
        """
        Возвращает длину последовательности.
        
        Returns:
            int: Количество символов в последовательности
        """
        return len(self.sequence)
    
    def alphabet(self):
        """
        Определяет тип алфавита последовательности.
        
        Проверяет последовательность на принадлежность к одному из алфавитов:
        DNA, RNA или Protein. Проверка выполняется в порядке приоритета.
        
        Returns:
            str: 'DNA', 'RNA', 'Protein' или 'unknown'
            
        Пример:
            >>> seq = Seq("test", "ATCGATCG")
            >>> seq.alphabet()
            'DNA'
        """

        seq_set = set(self.sequence)
        
        # Проверяем ДНК (содержит только A, T, C, G и дополнительные символы)
        if seq_set.issubset(self.DNA_BASES):
            return 'DNA'
        
        # Проверяем РНК (содержит только A, U, C, G и дополнительные символы)
        if seq_set.issubset(self.RNA_BASES):
            return 'RNA'
        
        # Проверяем белок
        if seq_set.issubset(self.PROTEIN_LETTERS):
            return 'Protein'
        
        return 'unknown'


class FastaReader:
    """
    Класс предназначен для чтения и обработки FASTA файлов.
    
    Он обеспечивает чтение больших FASTA файлов с использованием генераторов,
    проверку формата файла и последовательное извлечение записей.
    
    Атрибуты:
        file_path (str): Путь к FASTA файлу
        
    Пример:
        >>> reader = FastaReader("sequences.fasta")
        >>> if reader.is_valid_fasta():
        ...     for seq in reader:
        ...         # Обработка каждой последовательности
    """
    
    def __init__(self, file_path):
        """
        Инициализирует ридер FASTA файлов.
        
        Args:
            file_path (str): Путь к FASTA файлу для чтения
        """
        self.file_path = file_path
    
    def is_valid_fasta(self):
        """
        Проверяет, соответствует ли файл формату FASTA.
        
        Проверка выполняется по первому символу файла - должен быть '>'.
        
        Returns:
            bool: True если файл соответствует, False в случае ошибок или несоответствия формату
            
        Пример:
            >>> reader = FastaReader("sequences.fasta")
            >>> reader.is_valid_fasta()
            True
        """
        try:
            with open(self.file_path, 'r') as file:
                first_line = file.readline().strip()
                return first_line.startswith('>')
        except (IOError, UnicodeDecodeError):
            return False
    
    def read_records(self):
        """
        Генератор для чтения записей из FASTA файла.
        
        Читает файл построчно, собирает заголовки и последовательности,
        возвращает объекты Seq по мере чтения файла.
        
        Yields:
            Seq: Объекты последовательности
            
        Raises:
            ValueError: Если файл не соответствует формату FASTA
            
        Пример:
            >>> reader = FastaReader("sequences.fasta")
            >>> for seq in reader.read_records():
            ...     print(seq.header)
        """
        if not self.is_valid_fasta():
            raise ValueError("Файл не соответствует формату FASTA")
        
        with open(self.file_path, 'r') as file:
            header = None
            sequence_lines = []
            
            for line in file:
                line = line.strip()
                
                if line.startswith('>'):
                    # Если уже есть собранная последовательность, возвращаем её
                    if header is not None:
                        yield Seq(header, ''.join(sequence_lines))
                        sequence_lines = []
                    
                    header = line[1:].strip()  # Убираем '>' в начале
                
                elif line and header is not None:
                    # Добавляем строку последовательности
                    sequence_lines.append(line)
            
            # Возвращаем последнюю последовательность
            if header is not None:
                yield Seq(header, ''.join(sequence_lines))
    
    def __iter__(self):
        """
        Делает класс итерируемым.
        
        Returns:
            Iterator[Seq]: Итератор по последовательностям в файле
            
        Пример:
            >>> reader = FastaReader("sequences.fasta")
            >>> for seq in reader:  # Автоматически использует read_records()
            ...     print(seq.header)
        """
        return self.read_records()


def demonstrate_classes():

    """
    Интерактивная программа (функция) для анализа FASTA файлов.
    
    Запрашивает у пользователя путь к файлу, проверяет его корректность и выводит подробную информацию о всех последовательностях в файле.
    
    Программа выводит для каждой последовательности:
        - Заголовок
        - Длину
        - Тип алфавита (ДНК, РНК, белковый)
        - Первые 60 символов последовательности
        
    Пример использования программы:
        >>> demonstrate_classes()
        Введите путь к FASTA файлу: sequences.fasta
        Анализ файла: sequences.fasta
        ============================================================
        <BLANKLINE>
        Последовательность #1:
          Заголовок: seq1 ДНК последовательность
          Длина: 120
          Тип: DNA
          Начало: ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG 
        <BLANKLINE> 
    """
    # Ввод пути к FASTA файлу с клавиатуры
    file_path = input("Введите путь к FASTA файлу: ")
    
    # Создаем ридер
    reader = FastaReader(file_path)
    
    # Проверяем на соответсвие FASTA формату
    if not reader.is_valid_fasta():
        print(f"Ошибка: файл {file_path} не является валидным FASTA файлом")
        return
    
    # Анализируем последовательности
    print(f"Анализ файла: {file_path}")
    print("=" * 60)
    
    for i, seq in enumerate(reader, 1):
        print(f"\nПоследовательность #{i}:")
        print(f"  Заголовок: {seq.header}")
        print(f"  Длина: {len(seq)}")
        print(f"  Тип: {seq.alphabet()}")
        print(f"  Начало: {seq.sequence[:60]}")
    
    print("\n" + "=" * 60)